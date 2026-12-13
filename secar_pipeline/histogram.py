from pathlib import Path
import json
import time
import h5py
import numpy as np
from .common import DETECTORS,atomic_h5,record_metadata,require_stage


def inside_polygon(x,y,points):
    """Odd-node test with the same half-open comparisons as ROOT TMath::IsInside."""
    odd=False;j=len(points)-1
    for i,(xi,yi) in enumerate(points):
        xj,yj=points[j]
        if ((yi<y and yj>=y) or (yj<y and yi>=y)) and xi+(y-yi)/(yj-yi)*(xj-xi)<x:
            odd=not odd
        j=i
    return odd


class Histogram:
    """Sparse accumulation with explicit per-axis underflow/overflow bins."""
    def __init__(self,definition):
        self.definition=definition;self.axes=definition['axes']
        self.shape=tuple(int(a[0])+2 for a in self.axes);self.counts={};self.entries=0
    def fill(self,*values):
        if not values:return
        arrays=np.broadcast_arrays(*[np.atleast_1d(v) for v in values])
        if len(arrays)!=len(self.axes):raise ValueError('histogram dimension mismatch')
        if arrays[0].size==0:return
        indices=[]
        for values,(n,low,high) in zip(arrays,self.axes):
            values=np.asarray(values,dtype=np.float64).ravel()
            if not np.all(np.isfinite(values)):raise ValueError('non-finite histogram coordinate')
            idx=np.floor(n*(values-low)/(high-low)).astype(np.int64)+1
            idx[values<low]=0;idx[values>=high]=int(n)+1
            indices.append(idx)
        flat=np.ravel_multi_index(tuple(indices),self.shape)
        keys,counts=np.unique(flat,return_counts=True)
        for key,count in zip(keys,counts):self.counts[int(key)]=self.counts.get(int(key),0)+int(count)
        self.entries+=arrays[0].size
    def save(self,parent,name):
        g=parent.create_group(name);g.attrs['title']=self.definition['title'];g.attrs['entries']=self.entries
        g.attrs['flow_bins']='index0 underflow; index nbins+1 overflow; regular bins 1..nbins'
        g.attrs['axis_order']='x,y' if len(self.axes)==2 else 'x'
        for i,(n,lo,hi) in enumerate(self.axes):g.create_dataset('edges_'+str(i),data=np.linspace(lo,hi,int(n)+1))
        # Sparse on disk: zero chunks are never allocated. Counts include flow bins.
        chunk=(min(self.shape[0],256),) if len(self.shape)==1 else tuple(min(n,128) for n in self.shape)
        ds=g.create_dataset('counts',shape=self.shape,dtype='<u8',chunks=chunk,compression='gzip',compression_opts=1,fillvalue=0)
        blocks={}
        for flat,count in self.counts.items():
            coords=np.unravel_index(flat,self.shape);block=tuple(c//n for c,n in zip(coords,chunk))
            if block not in blocks:
                origin=tuple(i*n for i,n in zip(block,chunk));shape=tuple(min(n,total-o) for n,total,o in zip(chunk,self.shape,origin))
                blocks[block]=np.zeros(shape,dtype=np.uint64)
            local=tuple(c-i*n for c,i,n in zip(coords,block,chunk));blocks[block][local]=count
        for block,values in blocks.items():
            slices=tuple(slice(i*n,i*n+s) for i,n,s in zip(block,chunk,values.shape));ds[slices]=values


def histogram(sorted_path,output,config,overwrite=False,chunk_events=25000):
    if chunk_events<1:raise ValueError('chunk_events must be positive')
    if Path(sorted_path).resolve()==Path(output).resolve():raise ValueError('input and output must differ')
    definitions=json.loads(Path(config['histogram_definitions']).read_text());corrected=config['profile']=='corrected'
    if corrected:
        for name in ('h_ec_LS','h_mc_LS'):definitions[name]['axes'][0]=[9,.5,9.5]
        definitions['h_pm_LS_n_tof']['axes'][0]=[9,.5,9.5]
    hs={name:Histogram(d) for name,d in definitions.items()}
    cuts=json.loads(Path(config['cuts']).read_text());threshold=float(config['ls_long_threshold'])
    start=time.monotonic();n_events=0
    def fill(name,*values):hs[name].fill(*values)
    with h5py.File(sorted_path,'r') as src,atomic_h5(output,overwrite) as out:
        require_stage(src,'sorted');record_metadata(out,'histograms',config,[sorted_path])
        # Cuts/gates may change, but do not label sorted energies with a different calibration.
        from .common import sha256
        if src.attrs.get('simap_sha256')!=sha256(config['simap']):raise ValueError('histogram config SiMap differs from sorted calibration')
        out.attrs['sorted_configuration_json']=src.attrs['configuration_json']
        events=src['sorted/events']
        for base in range(0,len(events),chunk_events):
            ev=events[base:base+chunk_events];data={};indices={}
            for det in DETECTORS:
                lo=int(ev[0][det+'_offset']);hi=int(ev[-1][det+'_offset']+ev[-1][det+'_count'])
                data[det]=src['sorted/'+det+'/hits'][lo:hi]
                counts=ev[det+'_count'].astype(np.int64)
                indices[det]=np.arange(hi-lo)-np.repeat(ev[det+'_offset'].astype(np.int64)-lo,counts)
                if det!='SiMon3':fill('h_m_'+('IC_dE' if det=='IC' else det),counts)
            for det in ('SiMon1','SiMon2'):fill('h_e_'+det,data[det]['energy'])
            for det in ('SiF','SiB'):
                a=data[det];positive=a['energy']>0
                fill('h_e_'+det,a['energy'][positive]);fill('h_ep_'+det,a['energy'][positive],a['channel'][positive])
                if det=='SiF':
                    fill('h_em_SiF',a['energy'][positive],indices[det][positive])
                    fill('h_pm_SiF',a['channel'][positive],indices[det][positive])
            ic=data['IC'];fill('h_e_IC_dE',ic['energy'][ic['energy']>0])
            ls=data['LS'];mask=(ls['gate_long']>threshold)&(ls['gate_short']>0)&(ls['channel']>=1)&(ls['channel']<=9)
            goodls=ls[mask];psd=(goodls['gate_long']-goodls['gate_short'])/goodls['gate_long']
            fill('h_ec_LS',goodls['channel'],goodls['gate_long']);fill('h_psd_LS_all',goodls['gate_long'],psd)
            for ch in range(1,10):
                take=goodls['channel']==ch
                fill(f'h_psd_LS{ch}',goodls['gate_long'][take],psd[take])
                fill(f'h_ph_psd_LS{ch}',goodls['pulse_height'][take],psd[take])
            # Coincidences only require events with front hits; no scan of all empty windows.
            offsets={d:int(ev[0][d+'_offset']) for d in DETECTORS}
            for event in ev[ev['SiF_count']>0]:
                local={d:data[d][int(event[d+'_offset'])-offsets[d]:int(event[d+'_offset'])-offsets[d]+int(event[d+'_count'])] for d in ('SiF','SiB','IC','LS')}
                front,back,ics,lsh=(local[d] for d in ('SiF','SiB','IC','LS'))
                accepted=[]
                for k,l in enumerate(lsh):
                    ch=int(l['channel'])
                    if 1<=ch<=9 and l['gate_long']>threshold and l['gate_short']>0:
                        p=float((l['gate_long']-l['gate_short'])/l['gate_long'])
                        accepted.append((k,l,p,inside_polygon(float(l['gate_long']),p,cuts[str(ch)])))
                for i,f in enumerate(front):
                    if f['energy']<=0:continue
                    e=float(f['energy']);strip=int(f['channel']);ftime=float(f['time_ns'])
                    for b in back:
                        if b['energy']>0:
                            fill('h_e_SiFB',e,b['energy']);fill('h_e_SiFBdiff',e-b['energy']);fill('h_p_Si',strip,b['channel'])
                    def positions(name):
                        if corrected:
                            for b in back:
                                if b['energy']>0:fill(name,strip,b['channel'])
                        else:
                            # C++ bytewise memset(-2) on the back-channel buffer.
                            bstrip=int(back[i]['channel']) if i<len(back) else -16843010
                            fill(name,strip,bstrip)
                    for j,ic in enumerate(ics):
                        if ic['energy']<=0:continue
                        ie=float(ic['energy']);itime=float(ic['time_ns'])
                        fill('h_pid',e,ie);fill('h_e_SiF_IC',e);fill('h_p_IC',ie,strip);fill('h_IC_dE_SiF',ie)
                        for k,l,p,neutron in accepted:
                            ch=int(l['channel']);dt=ftime-float(l['time_ns'])
                            fill('h_et_LS_IC',itime-l['time_ns'],ie);fill('h_pid_LS',e,ie)
                            if not neutron:continue
                            fill('h_pid_n',e,ie);fill('h_et_LS_IC_n',itime-l['time_ns'],ie)
                            fill('h_tp_SiF_n',itime-l['time_ns'],strip);fill('h_ep_SiF_n',e,strip);positions('h_p_Si_IC_n')
                            fill('h_em_SiF_n',e,i);fill('h_pm_SiF_n',strip,i)
                            fill('h_m_IC_dE_n',j);fill('h_m_SiF_n',i);fill('h_m_LS_n',k)
                            tof=config['tof_ns'];eg=config['front_energy_gate_MeV'];ig=config['ic_energy_gate_MeV']
                            if tof[0]<dt<tof[1]:fill('h_pid_n_tof',e,ie)
                            if tof[0]<dt<tof[1] and eg[0]<e<eg[1] and ig[0]<ie<ig[1]:
                                fill('h_pid_n_tof_e',e,ie);fill('h_ep_SiF_n_tof',e,strip);fill('h_et_LS_SiF_n_IC',dt,e)
                                fill('h_m_SiF_n_tof',i);fill('h_pm_LS_n_tof',ch,k);fill('h_m_LS_n_tof',k)
                                fill('h_psd_LS_SiF_n_tof_all',l['gate_long'],p);fill('h_p_IC_n_tof',ie,strip);positions('h_p_Si_IC_n_tof')
                    for k,l,p,neutron in accepted:
                        ch=int(l['channel']);dt=ftime-float(l['time_ns']);fill('h_et_LS_Si',dt,e)
                        if neutron:
                            fill('h_et_LS_SiF_n',dt,e);fill('h_ec_LS_SiF_n',e,strip);positions('h_p_Si_n')
                            if config['tof_ns'][0]<dt<config['tof_ns'][1]:
                                fill('h_ec_LS_SiF_n_tof',e,strip);positions('h_p_Si_n_tof')
                                fill(f'h_ph_psd_LS{ch}_SiF',l['pulse_height'],p);fill(f'h_psd_LS{ch}_SiF',l['gate_long'],p)
            n_events+=len(ev)
            if base%(chunk_events*10)==0:print(f'histogram: {n_events:,}/{len(events):,} events',flush=True)
        target=out.create_group('histograms')
        for name,hist in hs.items():hist.save(target.require_group(hist.definition['group']),name)
        out.create_dataset('cuts_json',data=json.dumps(cuts),dtype=h5py.string_dtype('utf-8'))
        summary={'events':n_events,'histograms':len(hs),'entries':{n:int(h.entries) for n,h in hs.items()},'seconds':time.monotonic()-start}
        out.attrs['summary_json']=json.dumps(summary)
    print('histogram:',json.dumps({k:v for k,v in summary.items() if k!='entries'}),flush=True)
    return summary
