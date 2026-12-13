import json
from pathlib import Path
import struct
import tempfile
import unittest
import h5py
import numpy as np
from secar_pipeline.decode import parse_built,decode,DecodeError
from secar_pipeline.build import build,pulse_shape
from secar_pipeline.common import load_config
from secar_pipeline.histogram import Histogram,inside_polygon,histogram

ROOT=Path(__file__).resolve().parents[1]

def record(crate=0,slot=2,ch=1,coarse=10,energy=4000,trace=None,freq=250,optional=()):
    if trace is None:trace=[100]*40;trace[8]=1000
    n=len(trace);assert n%2==0
    word0=ch+(slot<<4)+(crate<<8)+((4+len(optional))<<12)+((4+len(optional)+n//2)<<17)
    raw=struct.pack('<4I',word0,coarse,0,energy+(n<<16))+struct.pack('<'+'I'*len(optional),*optional)+struct.pack('<'+'H'*n,*trace)
    body=struct.pack('<II',(8+len(raw))//2,freq+(14<<16)+(15<<24))+raw
    bh=struct.pack('<IQII',20,coarse*8,0,0)
    inner=struct.pack('<II',8+len(bh)+len(body),30)+bh+body
    frag=struct.pack('<QIII',coarse*8,0,len(inner),0)+inner
    built=struct.pack('<I',4+len(frag))+frag
    return struct.pack('<II',8+len(bh)+len(built),30)+bh+built

class PipelineTests(unittest.TestCase):
    def setUp(self):self.temp=tempfile.TemporaryDirectory();self.p=Path(self.temp.name)
    def tearDown(self):self.temp.cleanup()
    def config(self,profile):return load_config(ROOT/'secar_pipeline/config'/f'{profile}.json')
    def test_decode_fields_and_strict_boundaries(self):
        meta,hits=parse_built(record());self.assertEqual(len(hits),1)
        h=hits[0];self.assertEqual((h['crate'],h['slot'],h['channel'],h['time_ns']),(0,2,1,80.))
        self.assertEqual(h['trace_length'],40)
        with self.assertRaises(DecodeError):parse_built(record()[:-1])
        with self.assertRaises(DecodeError):parse_built(record(freq=100))
    def test_hdf5_roundtrip_chunks_and_profiles(self):
        evt=self.p/'sample.evt';evt.write_bytes(record(coarse=10)+record(coarse=1000)+record(coarse=3000))
        raw=self.p/'raw.h5';decode([evt],raw,chunk_hits=1)
        with h5py.File(raw) as f:
            hits=f['raw/hits'][()];self.assertEqual(list(hits['trace_offset']),[0,40,80])
            self.assertEqual(list(f['raw/trace_samples'][()][[8,48,88]]),[1000]*3)
        for profile,expected in [('legacy',[2]),('corrected',[2,1])]:
            config=self.config(profile);out=self.p/(profile+'.h5');build(raw,out,config,chunk_events=1)
            with h5py.File(out) as f:
                self.assertEqual(list(f['sorted/events']['LS_count']),expected)
                self.assertTrue(f.attrs['complete']);self.assertEqual(len(f['sorted/LS/hits']),sum(expected))
            hist=self.p/(profile+'.hist.h5');histogram(out,hist,config,chunk_events=1)
            with h5py.File(hist) as f:
                g=f['histograms/LS/h_m_LS'];self.assertEqual(int(g.attrs['entries']),len(expected))
                self.assertEqual(int(g['counts'][()].sum()),len(expected))
        with self.assertRaises(FileExistsError):decode([evt],raw)
    def test_invalid_trace_flagged_and_strict_error(self):
        trace=[100]*40;trace[39]=1000
        with self.assertRaises(ValueError):pulse_shape(np.array(trace),self.config('legacy')['pulse_shape'])
        evt=self.p/'badtrace.evt';evt.write_bytes(record(trace=trace))
        raw=self.p/'raw.h5';decode([evt],raw)
        config=self.config('corrected');out=self.p/'flag.h5';build(raw,out,config)
        with h5py.File(out) as f:
            a=f['sorted/LS/hits'][()];self.assertEqual(int(a[0]['quality_flags']),1);self.assertEqual(float(a[0]['gate_long']),0.)
        config['invalid_trace_policy']='error';failed=self.p/'failed.h5'
        with self.assertRaises(ValueError):build(raw,failed,config)
        self.assertFalse(failed.exists())
    def test_per_strip_threshold_and_calibration(self):
        evt=self.p/'silicon.evt';evt.write_bytes(record(crate=1,slot=3,ch=1,energy=2500,trace=[]))
        raw=self.p/'raw.h5';decode([evt],raw)
        c=self.config('corrected');out=self.p/'sorted.h5';build(raw,out,c)
        with h5py.File(out) as f:
            a=f['sorted/SiF/hits'][()];self.assertEqual(len(a),1);self.assertEqual(int(a[0]['channel']),28)
    def test_flow_bins_polygon_and_truncated_eof(self):
        h=Histogram({'title':'test','axes':[[2,0.,2.]]});h.fill([-1.,0.,1.,2.])
        self.assertEqual(h.counts,{0:1,1:1,2:1,3:1})
        pts=[[0,0],[2,0],[2,2],[0,2],[0,0]]
        self.assertTrue(inside_polygon(1,1,pts));self.assertFalse(inside_polygon(3,1,pts))
        evt=self.p/'truncated.evt';evt.write_bytes(record()+b'123')
        out=self.p/'bad.h5'
        with self.assertRaises(DecodeError):decode([evt],out)
        self.assertFalse(out.exists())
    def test_optional_qdc_words_and_zero_length_trace(self):
        evt=self.p/'qdc.evt';words=list(range(8));evt.write_bytes(record(trace=[],optional=words))
        raw=self.p/'qdc.h5';decode([evt],raw,chunk_hits=1)
        with h5py.File(raw) as f:
            self.assertEqual(list(f['raw/optional_words'][()]),words)
            self.assertEqual(int(f['raw/hits'][0]['optional_length']),8)
            self.assertEqual(len(f['raw/trace_samples']),0)
    def test_config_validation_and_cli_full_pipeline(self):
        from secar_pipeline.cli import main
        evt=self.p/'cli.evt';evt.write_bytes(record(coarse=4000))
        target=self.p/'output'
        self.assertEqual(main(['run','--input',str(evt),'--output',str(target),'--run-number','123']),0)
        self.assertTrue((target/'run0123.summary.json').is_file())
        self.assertEqual(main(['run','--input',str(evt),'--output',str(target),'--run-number','123']),2)
        bad=json.loads((ROOT/'secar_pipeline/config/corrected.json').read_text());bad['window_ns']=0
        config=self.p/'bad.json';config.write_text(json.dumps(bad))
        with self.assertRaises(ValueError):load_config(config)
    def test_segment_boundary_and_chunk_invariance(self):
        a=self.p/'a.evt';b=self.p/'b.evt';a.write_bytes(record(coarse=10));b.write_bytes(record(coarse=1000))
        raw=self.p/'raw.h5';decode([a,b],raw,chunk_hits=1)
        configs=self.config('corrected')
        for chunk in (1,17):build(raw,self.p/f'out{chunk}.h5',configs,chunk_events=chunk)
        with h5py.File(self.p/'out1.h5') as a,h5py.File(self.p/'out17.h5') as b:
            np.testing.assert_array_equal(a['sorted/events'][()],b['sorted/events'][()])
            np.testing.assert_array_equal(a['sorted/LS/hits'][()],b['sorted/LS/hits'][()])
            self.assertEqual(int(a['sorted/events'][0]['LS_count']),2)

if __name__=='__main__':unittest.main()
