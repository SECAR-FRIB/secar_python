"""Add histogram files (output of the histogram stage) bin by bin, including underflow/overflow bins.

Inputs must come from the same analysis configuration (same SiMap, cuts, histogram definitions, gates, event
window, ...) unless allow_different_config is set; histogram names, shapes and bin edges must always match.
The same source (same histogram file or same sorted input) may not be added twice, also through an already
merged file. The output is a normal 'histograms' stage file, so plot, inspect and export-root work on it.
"""
from pathlib import Path
import json
import time
import h5py
import numpy as np
from .common import atomic_h5,record_metadata,require_stage,sha256

PATH_KEYS=('simap','cuts','histogram_definitions')


def _physics_config(text,shas):
    """Configuration without file locations: paths replaced by content hashes, config path dropped."""
    config=json.loads(text);config.pop('_config_path',None)
    for key in PATH_KEYS:
        if key in config:config[key]={'sha256':shas.get(key)}
    return config


def _histograms(f):
    found={}
    def visit(name,obj):
        if isinstance(obj,h5py.Group) and 'counts' in obj:found[name]=obj
    f['histograms'].visititems(visit)
    return found


def _leaves(path,f):
    """Original per-run histogram files behind an input (itself, or what it was merged from)."""
    if 'merged_inputs_json' in f.attrs:return json.loads(f.attrs['merged_inputs_json'])
    summary=json.loads(f.attrs.get('summary_json','{}'))
    return [{'histogram_file':str(Path(path).resolve()),'histogram_sha256':sha256(path),
             'sorted_inputs':json.loads(f.attrs.get('inputs_json','[]')),'events':summary.get('events'),
             'configuration':_physics_config(f.attrs['configuration_json'],
                 {k:f.attrs.get(k+'_sha256') for k in PATH_KEYS})}]


def merge(inputs,output,allow_different_config=False,overwrite=False):
    inputs=[Path(p) for p in inputs]
    if len(inputs)<2:raise ValueError('merge needs at least two histogram files')
    resolved=[p.resolve() for p in inputs]
    if len(set(resolved))!=len(resolved):raise ValueError('the same histogram file is listed twice')
    if Path(output).resolve() in resolved:raise ValueError('output must differ from the inputs')
    start=time.monotonic();files=[h5py.File(p,'r') for p in inputs]
    try:
        for p,f in zip(inputs,files):
            try:require_stage(f,'histograms')
            except ValueError as e:raise ValueError(f'{p}: {e}') from None
        leaves=[];seen_files=set();seen_sorted=set()
        for p,f in zip(inputs,files):
            for leaf in _leaves(p,f):
                if leaf['histogram_sha256'] in seen_files:raise ValueError(f'{p}: histogram file {leaf["histogram_file"]} is already included')
                for s in leaf['sorted_inputs']:
                    if s in seen_sorted:raise ValueError(f'{p}: sorted input {s} is already included')
                seen_files.add(leaf['histogram_sha256']);seen_sorted.update(leaf['sorted_inputs']);leaves.append(leaf)
        configs=[json.dumps(l['configuration'],sort_keys=True) for l in leaves]
        sorted_configs=[json.dumps(_physics_config(f.attrs['sorted_configuration_json'],{'simap':f.attrs.get('simap_sha256')}),sort_keys=True)
                        if 'sorted_configuration_json' in f.attrs else None for f in files]
        mixed=len(set(configs))>1 or len(set(sorted_configs))>1
        if mixed and not allow_different_config:
            raise ValueError('inputs were made with different configurations (SiMap, cuts, gates, ...); '
                             'use --allow-different-config only if adding them is physically meaningful')
        layouts=[_histograms(f) for f in files];names=sorted(layouts[0])
        for p,layout in zip(inputs[1:],layouts[1:]):
            if sorted(layout)!=names:raise ValueError(f'{p}: different set of histograms')
        for name in names:
            first=layouts[0][name]
            for p,layout in zip(inputs[1:],layouts[1:]):
                g=layout[name]
                if g['counts'].shape!=first['counts'].shape:raise ValueError(f'{p}: {name} has a different shape')
                for key in first:
                    if key.startswith('edges_') and not np.array_equal(g[key][()],first[key][()]):
                        raise ValueError(f'{p}: {name} has different bin edges')
        with atomic_h5(output,overwrite) as out:
            record_metadata(out,'histograms',None,inputs)
            if mixed:
                out.attrs['configuration_json']=json.dumps('MIXED: see merged_inputs_json')
                out.attrs['mixed_configuration']=True
            else:
                for key in ('configuration_json','sorted_configuration_json')+tuple(k+'_sha256' for k in PATH_KEYS):
                    if key in files[0].attrs:out.attrs[key]=files[0].attrs[key]
                out.attrs['mixed_configuration']=False
                if 'cuts_json' in files[0]:out.create_dataset('cuts_json',data=files[0]['cuts_json'][()],dtype=h5py.string_dtype('utf-8'))
            out.attrs['merged_inputs_json']=json.dumps(leaves)
            entries={}
            for name in names:
                total=np.zeros(layouts[0][name]['counts'].shape,dtype=np.uint64);n=0
                for layout in layouts:
                    g=layout[name];counts=g['counts'][()].astype(np.uint64);before=total.copy()
                    total+=counts
                    if np.any(total<before):raise OverflowError(f'{name}: bin count overflow')
                    n+=int(g.attrs['entries'])
                src=layouts[0][name];g=out.require_group('histograms/'+name)
                for key,value in src.attrs.items():g.attrs[key]=value
                g.attrs['entries']=n;entries[name.rsplit('/',1)[-1]]=n
                for key in src:
                    if key.startswith('edges_'):g.create_dataset(key,data=src[key][()])
                ds=g.create_dataset('counts',shape=total.shape,dtype='<u8',chunks=src['counts'].chunks,
                                    compression='gzip',compression_opts=1,fillvalue=0)
                for sl in ds.iter_chunks():
                    block=total[sl]
                    if block.any():ds[sl]=block
            events=[l['events'] for l in leaves]
            summary={'inputs':len(leaves),'events':sum(events) if None not in events else None,'histograms':len(names),
                     'mixed_configuration':mixed,'entries':entries,'seconds':time.monotonic()-start}
            out.attrs['summary_json']=json.dumps(summary)
    finally:
        for f in files:f.close()
    print('merge:',json.dumps({k:v for k,v in summary.items() if k!='entries'}),flush=True)
    return summary
