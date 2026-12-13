"""Prove that LS histogram changes are exactly the contributions from unsafe old integration windows."""
from pathlib import Path
import sys,json,argparse
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import h5py,numpy as np,uproot,awkward as ak
from secar_pipeline.histogram import Histogram
parser=argparse.ArgumentParser();parser.add_argument('--outputs',required=True);parser.add_argument('--references',required=True);parser.add_argument('--report',required=True);args=parser.parse_args()
p=Path(args.outputs);reference=Path(args.references)
with h5py.File(p/'run0123.sorted.h5') as f:
 rows=f['sorted/LS/hits'][()];flag=rows['quality_flags']!=0
with uproot.open(reference/'run0123-00_root.root') as f:
 t=f['t'];arrays={k:ak.to_numpy(ak.flatten(t[k].array(library='ak'))) for k in ['chan_LS','gate_long_LS','gate_short_LS','pulse_height_LS']}
mask=flag&(arrays['gate_long_LS']>100)&(arrays['gate_short_LS']>0)
ch=arrays['chan_LS'][mask];gl=arrays['gate_long_LS'][mask];gs=arrays['gate_short_LS'][mask];ph=arrays['pulse_height_LS'][mask];psd=(gl-gs)/gl
config=json.loads((Path(__file__).resolve().parents[1]/'secar_pipeline/config/histograms.json').read_text())
extra={name:Histogram(d) for name,d in config.items() if name=='h_ec_LS' or name=='h_psd_LS_all' or name.startswith('h_psd_LS') and '_SiF' not in name or name.startswith('h_ph_psd_LS') and '_SiF' not in name}
extra['h_ec_LS'].fill(ch,gl);extra['h_psd_LS_all'].fill(gl,psd)
for i in range(10):
 m=ch==i;extra[f'h_psd_LS{i}'].fill(gl[m],psd[m]);extra[f'h_ph_psd_LS{i}'].fill(ph[m],psd[m])
results=[]
with h5py.File(p/'run0123.hist.h5') as f,uproot.open(reference/'run0123.root') as root:
 old={obj.member('fName'):obj for obj in root['LS']}
 for name,h in extra.items():
  predicted=np.zeros(h.shape,dtype=np.int64)
  for flat,n in h.counts.items():predicted.flat[flat]=n
  difference=old[name].values(flow=True)-f['histograms/LS/'+name+'/counts'][()]
  np.testing.assert_array_equal(difference,predicted,err_msg=name)
  results.append(name)
r={'flagged_waveforms':int(flag.sum()),'flagged_previously_accepted_by_legacy':int(mask.sum()),'LS_histograms_verified':len(results),'all_difference_bins_explained':True}
Path(args.report).write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps(r,indent=2))
