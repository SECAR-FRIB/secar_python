import argparse
from pathlib import Path
import json
import sys
import h5py
from .common import load_config

DEFAULT_CONFIG=Path(__file__).resolve().parent/'config/corrected.json'

def main(argv=None):
    p=argparse.ArgumentParser(description='ROOT-free SECAR analysis: evt -> raw HDF5 -> sorted HDF5 -> histograms')
    sub=p.add_subparsers(dest='command',required=True)
    for name in ('decode','build','histogram','run'):
        q=sub.add_parser(name)
        q.add_argument('--input',required=True,nargs='+' if name in ('decode','run') else None,help='input path(s); supply segments in acquisition order')
        q.add_argument('--output',required=True,help='output file; output directory for run')
        q.add_argument('--config',default=str(DEFAULT_CONFIG))
        q.add_argument('--overwrite',action='store_true')
        q.add_argument('--chunk-size',type=int,default=25000)
        if name=='run':q.add_argument('--run-number',type=int,required=True)
    q=sub.add_parser('inspect');q.add_argument('file')
    q=sub.add_parser('plot');q.add_argument('file');q.add_argument('--histogram',default='Si/h_ep_SiF');q.add_argument('--output',required=True)
    q=sub.add_parser('merge',help='add histogram files of several runs bin by bin (including under/overflow)')
    q.add_argument('--input',required=True,nargs='+',help='two or more .hist.h5 files')
    q.add_argument('--output',required=True)
    q.add_argument('--allow-different-config',action='store_true',help='add inputs made with different configurations (recorded in the output)')
    q.add_argument('--overwrite',action='store_true')
    q=sub.add_parser('export-root',help='optional Uproot export; no ROOT installation needed');q.add_argument('file');q.add_argument('--output',required=True)
    args=p.parse_args(argv)
    try:
        if args.command=='inspect':
            with h5py.File(args.file,'r') as f:
                print(json.dumps({k:str(v) for k,v in f.attrs.items()},indent=2))
                f.visititems(lambda n,o:print(n,o.shape,o.dtype) if isinstance(o,h5py.Dataset) else None)
            return 0
        if args.command=='plot':
            from .view import plot
            plot(args.file,args.histogram,args.output);return 0
        if args.command=='merge':
            from .merge import merge
            merge(args.input,args.output,args.allow_different_config,args.overwrite);return 0
        if args.command=='export-root':
            from .view import export_root
            export_root(args.file,args.output);return 0
        if args.chunk_size<1:p.error('--chunk-size must be positive')
        from .decode import decode
        from .build import build
        from .histogram import histogram
        config=load_config(args.config)
        if args.command=='decode':decode(args.input,args.output,args.overwrite,args.chunk_size)
        elif args.command=='build':build(args.input,args.output,config,args.overwrite,args.chunk_size)
        elif args.command=='histogram':histogram(args.input,args.output,config,args.overwrite,args.chunk_size)
        elif args.command=='run':
            if args.run_number<0:raise ValueError('run number must be non-negative')
            out=Path(args.output);out.mkdir(parents=True,exist_ok=True);stem=f'run{args.run_number:04d}'
            raw=out/(stem+'.raw.h5');sorted_file=out/(stem+'.sorted.h5');hist=out/(stem+'.hist.h5')
            # Preflight all outputs before doing work.
            for file in (raw,sorted_file,hist,out/(stem+'.summary.json')):
                if file.exists() and not args.overwrite:raise FileExistsError(f'{file} exists; use a fresh output directory or --overwrite')
            summary={'decode':decode(args.input,raw,args.overwrite,args.chunk_size),
                     'build':build(raw,sorted_file,config,args.overwrite,args.chunk_size),
                     'histogram':histogram(sorted_file,hist,config,args.overwrite,args.chunk_size)}
            (out/(stem+'.summary.json')).write_text(json.dumps(summary,indent=2)+'\n')
        return 0
    except (ValueError,OSError,KeyError) as e:
        print(f'ERROR: {e}',file=sys.stderr);return 2
