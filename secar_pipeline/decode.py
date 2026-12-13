"""Strict reader for the validated NSCLDAQ 11/12 built DDAS, 250 MSPS layout.
Other frequencies/layouts fail explicitly; raw header/optional words are retained.
"""
from pathlib import Path
import collections
import hashlib
import json
import struct
import time
import numpy as np
from .common import HIT_DTYPE,BUILT_DTYPE,Appender,atomic_h5,record_metadata

class DecodeError(ValueError): pass

def _u32(data,offset):
    if offset<0 or offset+4>len(data):raise DecodeError('record boundary crossed')
    return struct.unpack_from('<I',data,offset)[0]

def _body_start(data,start,end):
    if start+12>end:raise DecodeError('missing ring/body header')
    n=_u32(data,start+8)
    if n<20 or start+8+n>end:raise DecodeError('expected NSCLDAQ 11/12 timestamped body header')
    ts,sid,barrier=struct.unpack_from('<QII',data,start+12)
    return start+8+n,ts,sid,barrier

def parse_built(data,source_file=0,ring_offset=0,event_id=0):
    """Return (event metadata, hits), without writing or importing ROOT."""
    if len(data)<8:raise DecodeError('short ring item')
    size,typ=struct.unpack_from('<II',data)
    if size!=len(data) or typ!=30:raise DecodeError('not a complete physics ring item')
    pos,outer_ts,outer_sid,outer_barrier=_body_start(data,0,size)
    if _u32(data,pos)!=size-pos:raise DecodeError('built-event byte count mismatch; unbuilt stream is unsupported')
    pos+=4;hits=[];fragment=0
    while pos<size:
        if pos+20>size:raise DecodeError('truncated fragment header')
        ts,sid,n,barrier=struct.unpack_from('<QIII',data,pos);pos+=20;end=pos+n
        if n<12 or end>size:raise DecodeError('fragment payload length exceeds event')
        if _u32(data,pos)!=n or _u32(data,pos+4)!=30:raise DecodeError('fragment is not a physics ring item')
        r,_,inner_sid,_=_body_start(data,pos,end)
        if r+8>end:raise DecodeError('missing module metadata')
        if _u32(data,r)*2!=end-r:raise DecodeError('inner body word count mismatch')
        device=_u32(data,r+4);freq=device&65535;res=(device>>16)&255;rev=device>>24
        if freq!=250:raise DecodeError(f'{freq} MSPS not yet validated/supported; refusing to guess timing')
        if res not in (14,16):raise DecodeError(f'unsupported ADC resolution {res}')
        q=r+8
        while q<end:
            if q+16>end:raise DecodeError('short Pixie hit header')
            w0,lo,w2,w3=struct.unpack_from('<4I',data,q)
            hl=(w0>>12)&31;el=(w0>>17)&16383;tl=(w3>>16)&32767
            if hl<4 or el<hl or q+4*el>end:raise DecodeError('invalid Pixie header/event length')
            if hl not in (4,8,12,16):raise DecodeError(f'unsupported optional/external-timestamp header length {hl}')
            if tl*2!=(el-hl)*4:raise DecodeError('trace length disagrees with event length')
            hi=w2&65535;frac=(w2>>16)&16383;ticks=lo+(hi<<32)
            ns=(ticks*2-((w2>>30)&1)+frac/16384.)*4.
            tr=data[q+hl*4:q+el*4];opt=data[q+16:q+hl*4]
            hits.append(dict(event_id=event_id,fragment_id=fragment,source_file=source_file,
                ring_offset=ring_offset,source_id=sid,fragment_time=ts,crate=(w0>>8)&15,
                slot=(w0>>4)&15,channel=w0&15,frequency=freq,resolution=res,revision=rev,
                energy=w3&65535,time_low=lo,time_high=hi,cfd_word=w2>>16,cfd_fraction=frac,
                time_ns=ns,coarse_ticks=ticks,finish_code=w0>>31,word0=w0,word3=w3,
                trace_length=tl,optional_length=hl-4,trace=tr,optional=opt))
            q+=el*4
        if q!=end:raise DecodeError('hit boundary disagrees with fragment')
        pos=end;fragment+=1
    return (event_id,source_file,ring_offset,outer_ts,outer_sid,outer_barrier),hits

def decode(inputs,output,overwrite=False,chunk_hits=25000):
    if chunk_hits<1:raise ValueError('chunk_hits must be positive')
    paths=[Path(p).resolve() for p in inputs]
    if not paths or len(paths)!=len(set(paths)):raise ValueError('provide unique input segment paths')
    if Path(output).resolve() in paths:raise ValueError('input and output paths must differ')
    counters=collections.Counter();sizes={p:p.stat().st_size for p in paths};digests=[]
    started=time.monotonic();nh=ne=nt=no=0;last_report=0
    reference=hashlib.md5();timestamps=hashlib.md5()
    with atomic_h5(output,overwrite) as out:
        record_metadata(out,'raw',inputs=paths)
        raw=out.create_group('raw');hit_writer=Appender(raw,'hits',HIT_DTYPE,chunk_hits)
        event_writer=Appender(raw,'built_events',BUILT_DTYPE,chunk_hits)
        trace_writer=Appender(raw,'trace_samples','<u2',max(chunk_hits,65536))
        opt_writer=Appender(raw,'optional_words','<u4',chunk_hits)
        ring_dtype=np.dtype([('source_file','<u4'),('offset','<u8'),('type','<u4'),('size','<u4'),('payload_offset','<u8'),('payload_length','<u4')])
        ring_writer=Appender(raw,'nonphysics_records',ring_dtype,1000)
        payload_writer=Appender(raw,'nonphysics_payload','u1',65536)
        hbuf=[];ebuf=[];tbuf=[];obuf=[];trlen=oplen=0;payload_offset=0
        def flush():
            nonlocal hbuf,ebuf,tbuf,obuf,trlen,oplen
            hit_writer.append(hbuf);event_writer.append(ebuf)
            if tbuf:trace_writer.append(np.frombuffer(b''.join(tbuf),dtype='<u2'))
            if obuf:opt_writer.append(np.frombuffer(b''.join(obuf),dtype='<u4'))
            hbuf=[];ebuf=[];tbuf=[];obuf=[];trlen=oplen=0
        for fi,path in enumerate(paths):
            file_digest=hashlib.sha256();offset=0
            with path.open('rb') as f:
                while offset<sizes[path]:
                    head=f.read(8)
                    if len(head)!=8:raise DecodeError(f'{path}:{offset}: partial ring header')
                    size,typ=struct.unpack('<II',head)
                    if size<8 or size>128*1024*1024 or offset+size>sizes[path]:raise DecodeError(f'{path}:{offset}: invalid/truncated ring size {size}')
                    data=head+f.read(size-8)
                    if len(data)!=size:raise DecodeError(f'{path}:{offset}: truncated payload')
                    file_digest.update(data);counters[typ]+=1
                    if typ==30:
                        try:meta,hits=parse_built(data,fi,offset,ne)
                        except DecodeError as e:raise DecodeError(f'{path}:{offset}: {e}') from e
                        ebuf.append(meta+(nh,len(hits)));reference.update(struct.pack('<I',len(hits)));ne+=1
                        for hit in hits:
                            hit['trace_offset']=nt;hit['optional_offset']=no
                            tr=hit.pop('trace');op=hit.pop('optional');nt+=len(tr)//2;no+=len(op)//4
                            tbuf.append(tr);obuf.append(op);trlen+=len(tr);oplen+=len(op)
                            hbuf.append(tuple(hit[n] for n in HIT_DTYPE.names));nh+=1
                            reference.update(struct.pack('<8I',hit['crate'],hit['slot'],hit['channel'],hit['energy'],hit['time_low'],hit['time_high'],hit['cfd_fraction'],hit['trace_length']))
                            reference.update(tr);timestamps.update(struct.pack('<d',hit['time_ns']))
                        if len(hbuf)>=chunk_hits:
                            flush()
                            if nh-last_report>=250000:
                                print(f'decode: {ne:,} built events, {nh:,} hits',flush=True);last_report=nh
                    else:
                        payload=data[8:]
                        ring_writer.append([(fi,offset,typ,size,payload_offset,len(payload))])
                        payload_writer.append(np.frombuffer(payload,dtype='u1'));payload_offset+=len(payload)
                    offset+=size
            if path.stat().st_size!=sizes[path]:raise DecodeError(f'{path} changed during reading')
            digests.append({'path':str(path),'size':sizes[path],'sha256':file_digest.hexdigest()})
        flush()
        summary={'built_events':ne,'hits':nh,'trace_samples':nt,'optional_words':no,
            'ring_types':dict(counters),'reference_fields_traces_md5':reference.hexdigest(),
            'reference_times_md5':timestamps.hexdigest(),'seconds':time.monotonic()-started}
        out.attrs['summary_json']=json.dumps(summary);out.attrs['source_files_json']=json.dumps(digests)
    print('decode:',json.dumps(summary),flush=True)
    return summary
