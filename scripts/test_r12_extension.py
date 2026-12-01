"""Behavioral checks for calibrated sampling and connected topology transfer."""
import random,sys,unittest,tempfile,subprocess
from pathlib import Path
from types import SimpleNamespace
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from ldpc_family import delivery
from ldpc_family.matrix_search import four_cycles,candidate,save
from ldpc_family.extension_search import nested_cover,expanded_components,calibrated_screen_grid,protected_population
from validate_search_frontier import choose_alternatives
from ldpc_family.search_validation import analyze


class ExtensionTests(unittest.TestCase):
    def test_naive_scaled_shifts_split_but_nested_covers_remain_connected(self):
        spec,p=delivery.baseline(7);qc=delivery.read_matrix(p,8,16)
        self.assertEqual(expanded_components(qc,8),1)
        for ratio,mode in [(2,8),(4,9)]:
            scaled=[[s*ratio if s>=0 else -1 for s in row] for row in qc]
            self.assertEqual(expanded_components(scaled,8*ratio),ratio)
            moved=nested_cover(qc,8,8*ratio,random.Random(42))
            self.assertEqual(four_cycles(moved,8*ratio),0)
            self.assertEqual(expanded_components(moved,8*ratio),1)
            self.assertTrue(all((s-t)%8==0 for row,old in zip(moved,qc) for s,t in zip(row,old) if s>=0))

    def test_screening_is_calibrated_to_measured_ber_not_one_snr_offset(self):
        points=[dict(ebn0_db=s,ber=b,frame_errors=100) for s,b in [(2.,1e-3),(2.2,1e-4),(2.4,3e-5),(2.6,1e-5)]]
        self.assertEqual(calibrated_screen_grid(points),[2.2,2.4])
        with self.assertRaises(ValueError):calibrated_screen_grid(points[-2:])

    def test_low_snr_rank_cannot_remove_every_known_weight_preserving_parent(self):
        base=SimpleNamespace(sha256='B',edges=93,distance_upper=12)
        weak=[SimpleNamespace(sha256=str(i),edges=93,distance_upper=8) for i in range(20)]
        protected=SimpleNamespace(sha256='P',edges=97,distance_upper=16)
        result=protected_population(weak+[protected,base],base,8)
        self.assertIn(protected,result);self.assertEqual(len(result),8);self.assertEqual(result[0],base)

    def test_source_crlf_and_evaluated_lf_have_different_byte_hashes_identical_decode_counts(self):
        spec,path=delivery.baseline(9);item=candidate(delivery.read_matrix(path,32,16),9,'baseline','delivery',(96,102))
        self.assertNotEqual(item.sha256,delivery.digest(path))
        keys=['frames','information_bits','bit_errors','frame_errors','error_square_sum','iterations_total','check_failed_frames','undetected_error_frames']
        with tempfile.TemporaryDirectory() as tmp:
            canonical=save(item,tmp);self.assertEqual(delivery.digest(canonical),item.sha256)
            for quant in ['10/8','9/7']:
                points=[]
                for matrix in [path,canonical]:
                    run=subprocess.run(delivery.command(9,matrix,quant,[.5],32,417),cwd=delivery.MODEL,capture_output=True,text=True,encoding='utf-8',check=True)
                    point=delivery.completed_events(run.stdout)[0];self.assertGreater(point['bit_errors'],0);points.append([point[k] for k in keys])
                self.assertEqual(*points)

    def test_guarded_same_edge_choice_replaces_known_bad_training_tail_option(self):
        rows=[dict(sha256='A',edges=93,distance_upper=8,score=2.,tail_training=dict(fer=7e-5)),
              dict(sha256='B',edges=93,distance_upper=12,score=2.05,tail_training=dict(fer=3e-5)),
              dict(sha256='C',edges=98,distance_upper=16,score=1.98,tail_training=dict(fer=3e-5))]
        selected=choose_alternatives(rows,93,4e-5,known_weight_floor=12,guard_same_edge=True)
        self.assertEqual([x['sha256'] for x in selected],['C','B'])
        self.assertIn('same_edge_guarded',selected[1]['selection_roles'])

    def test_large_snr_gap_cannot_be_reported_as_a_fine_target_gain(self):
        records=[]
        for snr,errors in [(2.,5120),(2.2,1280)]:
            records.append(dict(identity=dict(family=0,batch=0),point=dict(ebn0_db=snr,frames=1000000,information_bits=256000000,
                bit_errors=errors,frame_errors=300,error_square_sum=errors*20,iterations_total=27000000,
                check_failed_frames=0,undetected_error_frames=0,decode_seconds=0.)))
        result=analyze(records,records,max_bracket_width=.05)
        self.assertEqual(result['status'],'insufficient_fine_bracket');self.assertIsNone(result['gain_db'])


if __name__=='__main__':unittest.main()
