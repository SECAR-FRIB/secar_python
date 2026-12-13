from contextlib import contextmanager
from pathlib import Path
import hashlib
import json
import os
import time
import uuid
import h5py
import numpy as np
from . import __version__

SCHEMA_VERSION = 1
DETECTORS = ('LS', 'SiF', 'SiB', 'IC', 'SiMon1', 'SiMon2', 'SiMon3')
HIT_DTYPE = np.dtype([
    ('event_id','<u8'), ('fragment_id','<u4'), ('source_file','<u4'),
    ('ring_offset','<u8'), ('source_id','<u4'), ('fragment_time','<u8'),
    ('crate','u1'), ('slot','u1'), ('channel','u1'),
    ('frequency','<u2'), ('resolution','u1'), ('revision','u1'),
    ('energy','<u4'), ('time_low','<u4'), ('time_high','<u4'),
    ('cfd_word','<u4'), ('cfd_fraction','<u4'), ('time_ns','<f8'),
    ('coarse_ticks','<u8'), ('finish_code','u1'),
    ('word0','<u4'), ('word3','<u4'),
    ('trace_offset','<u8'), ('trace_length','<u4'),
    ('optional_offset','<u8'), ('optional_length','<u4'),
])
BUILT_DTYPE = np.dtype([
    ('event_id','<u8'), ('source_file','<u4'), ('ring_offset','<u8'),
    ('timestamp','<u8'), ('source_id','<u4'), ('barrier','<u4'),
    ('hit_offset','<u8'), ('hit_count','<u4'),
])
SORTED_HIT_DTYPE = np.dtype([
    ('channel','<i4'), ('energy_raw','<i8'), ('energy','<f8'),
    ('time_ns','<f8'), ('gate_short','<f8'), ('gate_long','<f8'),
    ('pulse_height','<f8'), ('raw_hit_index','<u8'), ('quality_flags','<u4'),
])
EVENT_DTYPE = np.dtype([
    ('event_id','<u8'), ('start_ns','<f8'), ('last_hit_ns','<f8'),
    ('first_raw_hit','<u8'), ('last_raw_hit','<u8'),
] + [(field,dtype) for det in DETECTORS for field,dtype in
     [(det+'_offset','<u8'),(det+'_count','<u4')]] + [
    ('energy_Pulser_JENSA','<i8'),('time_Pulser_JENSA','<f8'),
    ('energy_Pulser_FP','<i8'),('time_Pulser_FP','<f8'),
    ('time_RFQ','<f8'),('time_EBIT','<f8'),('tmax','<f8'),
])

def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''): h.update(b)
    return h.hexdigest()


def load_config(path):
    path=Path(path).resolve()
    config=json.loads(path.read_text())
    config['_config_path']=str(path)
    for name in ('simap','cuts','histogram_definitions'):
        if name in config:
            config[name]=str((path.parent/config[name]).resolve())
    if config.get('profile') not in ('legacy','corrected'):
        raise ValueError('config profile must be legacy or corrected')
    if config.get('window_ns',0)<=0: raise ValueError('window_ns must be positive')
    if config.get('silicon_threshold_mode') not in ('legacy_first','per_strip'):
        raise ValueError('silicon_threshold_mode must be legacy_first or per_strip')
    if config.get('invalid_trace_policy','flag') not in ('flag','error'):
        raise ValueError('invalid_trace_policy must be flag or error')
    pulse=config['pulse_shape']
    if not (pulse['baseline_tail']>0 and pulse['start_before_peak']>=0 and 0<pulse['short_samples']<=pulse['long_samples']):
        raise ValueError('invalid PSD integration configuration')
    for name in ('tof_ns','front_energy_gate_MeV','ic_energy_gate_MeV'):
        if len(config[name])!=2 or config[name][0]>=config[name][1]:raise ValueError('invalid gate '+name)
    return config


def record_metadata(f,stage,config=None,inputs=()):
    f.attrs['schema_version']=SCHEMA_VERSION
    f.attrs['software_version']=__version__
    f.attrs['stage']=stage
    f.attrs['complete']=False
    f.attrs['created_unix']=time.time()
    f.attrs['inputs_json']=json.dumps([str(Path(p).resolve()) for p in inputs])
    if config:
        f.attrs['configuration_json']=json.dumps(config,sort_keys=True)
        for name in ('simap','cuts','histogram_definitions'):
            if config.get(name): f.attrs[name+'_sha256']=sha256(config[name])


def require_stage(f,stage):
    if not f.attrs.get('complete',False): raise ValueError('input file is incomplete')
    if f.attrs.get('stage')!=stage: raise ValueError(f'expected {stage} HDF5 input')
    if f.attrs.get('schema_version')!=SCHEMA_VERSION: raise ValueError('unsupported schema version')


@contextmanager
def atomic_h5(path,overwrite=False):
    path=Path(path).resolve();path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists() and not overwrite: raise FileExistsError(f'{path} exists; use --overwrite explicitly')
    tmp=path.with_name(path.name+'.partial-'+uuid.uuid4().hex)
    try:
        with h5py.File(tmp,'w') as f:
            yield f
            f.attrs['complete']=True
            f.flush()
        if path.exists() and not overwrite: raise FileExistsError(path)
        os.replace(tmp,path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


class Appender:
    """Buffered append-only numeric datasets; no HDF5 variable-length object arrays."""
    def __init__(self,group,name,dtype,chunk=25000):
        self.dataset=group.create_dataset(name,shape=(0,),maxshape=(None,),dtype=dtype,
            chunks=(chunk,),compression='gzip',compression_opts=1,shuffle=True)
    def append(self,rows):
        if len(rows)==0:return
        arr=np.asarray(rows,dtype=self.dataset.dtype);n=len(self.dataset)
        self.dataset.resize((n+len(arr),));self.dataset[n:]=arr
