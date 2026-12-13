"""Optional validation against legacy ROOT references using Uproot, never PyROOT.
Run from the package folder. Outputs JSON; differences from flagged PSD are explicit.
"""
import argparse,hashlib,json,struct
from pathlib import Path
import numpy as np
import h5py
import uproot
import awkward as ak


def raw_roundtrip(path,expected):
    geo=hashlib.md5();traces=hashlib.md5();times=hashlib.md5()
    with h5py.File(path) as f:
        h=f['raw/hits'];samples=f['raw/trace_samples']
        for start in range(0,len(h),100000):
            a=h[start:start+100000]
            packed=np.column_stack([a[k] for k in ('crate','slot','channel','energy','time_low','time_high','cfd_fraction','trace_length')]).astype('<u4')
            geo.update(packed.tobytes());times.update(a['time_ns'].astype('<f8').tobytes())
        for start in range(0,len(samples),1000000):traces.update(samples[start:start+1000000].astype('<u2').tobytes())
        result={'hits':len(h),'physics_events':len(f['raw/built_events']),'hit_fields_md5':geo.hexdigest(),'times_md5':times.hexdigest(),'traces_md5':traces.hexdigest()}
    result['matches_reference']=all(result[k]==expected[k] for k in result)
    return result


def compare_sorted(path,reference):
    specs={
      'LS':{'channel':'chan_LS','energy_raw':'energy_raw_LS','time_ns':'time_LS','gate_short':'gate_short_LS','gate_long':'gate_long_LS','pulse_height':'pulse_height_LS'},
      'SiF':{'channel':'chan_SiF','energy_raw':'energy_raw_SiF','energy':'energy_SiF','time_ns':'time_SiF'},
      'SiB':{'channel':'chan_SiB','energy_raw':'energy_raw_SiB','energy':'energy_SiB','time_ns':'time_SiB'},
      'IC':{'energy_raw':'energy_raw_IC_dE','energy':'energy_IC_dE','time_ns':'time_IC_dE'},
    }
    for i in (1,2,3):specs[f'SiMon{i}']={'energy_raw':f'energy_raw_SiMon{i}','energy':f'energy_SiMon{i}','time_ns':f'time_SiMon{i}'}
    branches=[br for d in specs.values() for br in d.values()]
    branches += ['mult_'+('IC_dE' if d=='IC' else d) for d in specs]
    scalars={'start_ns':'trigger','energy_Pulser_JENSA':'energy_Pulser_JENSA','time_Pulser_JENSA':'time_Pulser_JENSA','energy_Pulser_FP':'energy_Pulser_FP','time_Pulser_FP':'time_Pulser_FP','time_RFQ':'time_RFQ','time_EBIT':'time_EBIT','tmax':'tmax'}
    branches+=list(scalars.values());result={};excluded=0
    def compare(name,a,b):
        a=np.asarray(a);b=np.asarray(b)
        if a.shape!=b.shape:raise AssertionError(f'{name}: length mismatch {a.shape} vs {b.shape}')
        d=np.abs(a.astype(np.float64)-b.astype(np.float64))
        out=result.setdefault(name,{'checked_values':0,'different_values':0,'max_abs_difference':0.})
        out['checked_values']+=int(a.size);out['different_values']+=int(np.count_nonzero(a!=b))
        if d.size:out['max_abs_difference']=max(out['max_abs_difference'],float(d.max()))
    with h5py.File(path) as f,uproot.open(reference) as rf:
        events=f['sorted/events'];t=rf['t'];assert len(events)==t.num_entries
        for start in range(0,len(events),100000):
            ev=events[start:start+100000];end=start+len(ev);r=t.arrays(branches,entry_start=start,entry_stop=end,library='ak',how=dict)
            for field,br in scalars.items():compare(field,ev[field],ak.to_numpy(r[br]))
            for det,fields in specs.items():
                br='mult_'+('IC_dE' if det=='IC' else det);compare('mult_'+det,ev[det+'_count'],ak.to_numpy(r[br]))
                lo=int(ev[0][det+'_offset']);hi=int(ev[-1][det+'_offset']+ev[-1][det+'_count']);a=f['sorted/'+det+'/hits'][lo:hi]
                if det=='LS':excluded+=int(np.count_nonzero(a['quality_flags']))
                for field,br in fields.items():
                    b=ak.to_numpy(ak.flatten(r[br]));x=a[field]
                    if det=='LS' and field in ('gate_short','gate_long','pulse_height'):
                        mask=a['quality_flags']==0;x=x[mask];b=b[mask]
                    compare(det+'.'+field,x,b)
    return {'fields':result,'flagged_LS_waveforms_excluded_from_PSD_comparison':excluded,'all_checked_values_exact':all(v['different_values']==0 for v in result.values())}


def compare_histograms(path,reference):
    results=[]
    with h5py.File(path) as f,uproot.open(reference) as rf:
        for group in f['histograms']:
            old={obj.member('fName'):obj for obj in rf[group]}
            for name,g in f['histograms/'+group].items():
                actual=g['counts'][()];ref=old[name].values(flow=True)
                if actual.shape!=ref.shape:raise AssertionError(f'{name}: bin shape differs')
                changed=np.count_nonzero(actual!=ref)
                results.append({'name':name,'different_bins':int(changed),'new_entries':int(g.attrs['entries']),'reference_entries':float(old[name].member('fEntries'))})
    return {'checked':len(results),'exact':sum(r['different_bins']==0 for r in results),'histograms':results}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--outputs',required=True);p.add_argument('--references',required=True);p.add_argument('--report',required=True);args=p.parse_args()
    out=Path(args.outputs);ref=Path(args.references)
    expected=json.loads((Path(__file__).parent/'run123_expectations.json').read_text())
    r={'raw':raw_roundtrip(out/'run0123.raw.h5',expected),
       'sorted':compare_sorted(out/'run0123.sorted.h5',ref/'run0123-00_root.root'),
       'histograms':compare_histograms(out/'run0123.hist.h5',ref/'run0123.root')}
    Path(args.report).write_text(json.dumps(r,indent=2)+'\n')
    print(json.dumps({'raw_roundtrip':r['raw']['matches_reference'],'sorted_exact':r['sorted']['all_checked_values_exact'],'flagged_waveforms':r['sorted']['flagged_LS_waveforms_excluded_from_PSD_comparison'],'histograms':r['histograms']['checked'],'exact_histograms':r['histograms']['exact']},indent=2))
