from pathlib import Path
import collections
import hashlib
import json
import math
import struct
import time
import h5py
import numpy as np
from .common import DETECTORS,EVENT_DTYPE,SORTED_HIT_DTYPE,Appender,atomic_h5,record_metadata,require_stage


def load_simap(path):
    rows=[]
    for lineno,line in enumerate(Path(path).read_text().splitlines(),1):
        text=line.split('#',1)[0].strip()
        if not text:continue
        fields=text.split()
        if len(fields)!=5:raise ValueError(f'SiMap line {lineno}: expected 5 fields')
        side,strip=int(fields[0]),int(fields[1]);gain,offset,threshold=map(float,fields[2:])
        if side not in (0,1) or not 0<=strip<32 or not all(math.isfinite(v) for v in (gain,offset,threshold)) or gain<=0 or threshold<0:
            raise ValueError(f'SiMap line {lineno}: invalid calibration or mapping')
        rows.append((side,strip,gain,offset,threshold))
    if len(rows)!=64 or len({(r[0],r[1]) for r in rows})!=64:raise ValueError('SiMap needs 64 unique side/strip entries in hardware order')
    return rows


def pulse_shape(trace,settings):
    """Match the legacy arithmetic order; reject windows that C++ would read out of bounds."""
    tail=int(settings['baseline_tail']);pre=int(settings['start_before_peak'])
    short=int(settings['short_samples']);long=int(settings['long_samples'])
    if len(trace)<tail:raise ValueError('LS trace shorter than baseline window')
    peak=int(np.argmax(trace));start=peak-pre
    if start<0 or start+long>len(trace):raise ValueError(f'LS integration window outside trace: peak={peak}, length={len(trace)}')
    baseline=float(sum(int(x) for x in trace[-tail:]))/tail
    sg=lg=0.0
    for j in range(start,start+long):
        sample=int(trace[j])
        if j<start+short:sg=sg+sample-baseline
        lg=lg+sample-baseline
    return sg,lg,float(int(trace[peak]))-baseline


def build(raw_path,output,config,overwrite=False,chunk_events=25000):
    if chunk_events<1:raise ValueError('chunk_events must be positive')
    if Path(raw_path).resolve()==Path(output).resolve():raise ValueError('input and output must differ')
    simap=load_simap(config['simap']);legacy=config['profile']=='legacy'
    window=float(config['window_ns']);settings=config['pulse_shape']
    icgain,icoffset=map(float,config['ic_calibration'])
    monitors=config['monitor_calibration'];mapping=config['mapping']
    totals=collections.Counter();maxima=collections.Counter();stats=collections.Counter();digest=hashlib.md5()
    start_clock=time.monotonic();n_events=0;ref=0.;last_time=0.;first_index=last_index=0;previous=None
    current={d:[] for d in DETECTORS};scalars={k:0 for k in EVENT_DTYPE.names if k.startswith(('energy_Pulser','time_Pulser','time_RFQ','time_EBIT','tmax'))}
    event_buffer=[];buffers={d:[] for d in DETECTORS};written={d:0 for d in DETECTORS};initialized=legacy
    with h5py.File(raw_path,'r') as raw,atomic_h5(output,overwrite) as out:
        require_stage(raw,'raw');record_metadata(out,'sorted',config,[raw_path])
        out.attrs['raw_source_files_json']=raw.attrs.get('source_files_json','[]')
        group=out.create_group('sorted');ew=Appender(group,'events',EVENT_DTYPE,chunk_events)
        writers={d:Appender(group.create_group(d),'hits',SORTED_HIT_DTYPE,chunk_events) for d in DETECTORS}
        def flush():
            nonlocal event_buffer,buffers
            ew.append(event_buffer)
            for d in DETECTORS:
                writers[d].append(buffers[d]);written[d]+=len(buffers[d])
            event_buffer=[];buffers={d:[] for d in DETECTORS}
        def emit():
            nonlocal n_events,current,scalars
            row=[n_events,ref,last_time,first_index,last_index];mult=[]
            for d in DETECTORS:
                hits=current[d];row.extend([written[d]+len(buffers[d]),len(hits)]);mult.append(len(hits))
                buffers[d].extend(hits);totals[d]+=len(hits);maxima[d]=max(maxima[d],len(hits))
            digest.update(struct.pack('<7I',*mult))
            row.extend(scalars[k] for k in EVENT_DTYPE.names[len(row):])
            event_buffer.append(tuple(row));n_events+=1
            if len(event_buffer)>=chunk_events:flush()
            current={d:[] for d in DETECTORS};scalars={k:0 for k in scalars}
        hits=raw['raw/hits'];traces=raw['raw/trace_samples']
        batch=25000
        for base in range(0,len(hits),batch):
            rows=hits[base:base+batch]
            lo=int(rows[0]['trace_offset']);hi=int(rows[-1]['trace_offset']+rows[-1]['trace_length'])
            samples=traces[lo:hi]
            for i,h in enumerate(rows):
                index=base+i;ns=float(h['time_ns'])
                if previous is not None and ns<previous:stats['backward_adjacent_times']+=1
                previous=ns
                if not initialized:
                    ref=ns;first_index=index;initialized=True
                elif ns-ref>window:
                    emit();ref=ns;first_index=index
                last_time=ns;last_index=index
                crate,slot,ch,en=(int(h[k]) for k in ('crate','slot','channel','energy'))
                det=None;channel=ch;energy=float(en);sg=lg=ph=0.;quality=0
                if [crate,slot]==mapping['LS']:
                    if not config['ls_channels'][0]<=ch<=config['ls_channels'][1]:stats['excluded_LS_channels']+=1;continue
                    det='LS';length=int(h['trace_length'])
                    if length:
                        offset=int(h['trace_offset'])-lo
                        try:sg,lg,ph=pulse_shape(samples[offset:offset+length],settings)
                        except ValueError as e:
                            if config.get('invalid_trace_policy','flag')=='error':raise ValueError(f'raw hit {index}, LS {ch}: {e}') from e
                            quality|=1;stats['invalid_LS_integration_window']+=1
                            stats[f'invalid_LS_channel_{ch}']+=1
                    else:quality|=2;stats['LS_without_trace']+=1
                elif [crate,slot,ch]==mapping['IC']:
                    det='IC';energy=en*icgain+icoffset
                elif [crate,slot,ch] in (mapping['SiMon1'],mapping['SiMon2'],mapping['SiMon3']):
                    det=next(d for d in ('SiMon1','SiMon2','SiMon3') if [crate,slot,ch]==mapping[d])
                    gain,offset=monitors[det];energy=en*gain+offset
                elif crate==mapping['silicon_crate'] and mapping['silicon_first_slot']<=slot<=mapping['silicon_last_slot']:
                    hw=(slot-mapping['silicon_first_slot'])*16+ch;side,channel,gain,offset,threshold=simap[hw]
                    if config['silicon_threshold_mode']=='legacy_first':threshold=simap[0][4]
                    if en<=threshold or en>=config['silicon_raw_upper']:continue
                    det='SiF' if side==0 else 'SiB';energy=en*gain+offset
                else:
                    for name in ('Pulser_JENSA','Pulser_FP'):
                        if [crate,slot,ch]==mapping[name]:scalars['energy_'+name]=en;scalars['time_'+name]=ns
                    for name in ('RFQ','EBIT'):
                        if [crate,slot,ch]==mapping[name]:scalars['time_'+name]=ns
                if det is not None:current[det].append((channel,en,energy,ns,sg,lg,ph,index,quality))
            if base%(batch*10)==0:print(f'build: {min(base+batch,len(hits)):,}/{len(hits):,} hits',flush=True)
        pending={d:len(v) for d,v in current.items()}
        if initialized and config['flush_final_window']:emit()
        flush()
        summary={'events':n_events,'detector_hits':dict(totals),'max_multiplicities':dict(maxima),
            'diagnostics':dict(stats),'event_multiplicities_md5':digest.hexdigest(),
            'final_window_written':bool(initialized and config['flush_final_window']),
            'final_window_hits':pending,'seconds':time.monotonic()-start_clock}
        out.attrs['summary_json']=json.dumps(summary)
    print('build:',json.dumps(summary),flush=True)
    return summary
