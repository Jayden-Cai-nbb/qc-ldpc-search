"""Behavioral regressions for matrix identity, QC moves and independent scoring."""
import json,random,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import family_pipeline as fp
from ldpc_family import delivery,profiles,mode_settings
from ldpc_family.matrix_search import candidate,mutate,de_shift,save
from ldpc_family.search_evaluation import Evaluator,stream_seed,crossing
from ldpc_family.search_validation import bootstrap_gain,roots
from ldpc_family.search_precision import target_rank
from validate_search_frontier import choose_alternatives
from ldpc_family.paired_tail import paired_tail_bounds,LAMBDAS


class MatrixSearchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _,cls.path=delivery.baseline(7)
        cls.qc=delivery.read_matrix(cls.path,8,16)
        cls.base=candidate(cls.qc,7,'baseline','delivery',(92,98))

    def test_saved_bytes_are_the_evaluated_identity(self):
        with tempfile.TemporaryDirectory() as d:
            path=save(self.base,Path(d));self.assertEqual(delivery.digest(path),self.base.sha256)
            self.assertEqual(self.base.sha256,delivery.digest(self.path))

    def test_voltage_gauge_preserves_identity_and_codeword_bound(self):
        rng=random.Random(71);a=[rng.randrange(8) for _ in range(16)];b=[rng.randrange(8) for _ in range(32)]
        moved=[[(s+a[r]-b[c])%8 if s>=0 else -1 for c,s in enumerate(row)] for r,row in enumerate(self.qc)]
        item=candidate(moved,7,'gauge','baseline',(92,98))
        self.assertIsNotNone(item);self.assertNotEqual(item.sha256,self.base.sha256)
        self.assertEqual(item.canonical_sha256,self.base.canonical_sha256)
        self.assertEqual(item.distance_upper,self.base.distance_upper)

    def test_operators_keep_encoding_and_witness_syndrome(self):
        rng=random.Random(20261029)
        for kind in ['shift','h1_move','h1_swap','h2_move','coupled','add','delete']:
            item=None
            for _ in range(200):
                item=mutate(self.base,rng,(92,98),kind)
                if item:break
            self.assertIsNotNone(item,kind)
            values=set(item.witness_positions)
            self.assertTrue(values)
            for row in item.qc:
                for bit in range(8):
                    self.assertEqual(sum(c*8+(bit+s)%8 in values for c,s in enumerate(row) if s>=0)%2,0)
        self.assertEqual(self.base.qc,tuple(tuple(r) for r in self.qc))

    def test_discrete_de_changes_concrete_chord_coordinates(self):
        rng=random.Random(19);donors=[]
        for _ in range(100):
            item=mutate(self.base,rng,(92,98),'shift')
            if item:donors.append(item)
            if len(donors)>=8:break
        children=[de_shift(self.base,donors,rng,(92,98)) for _ in range(100)]
        self.assertTrue(any(x is not None and x.sha256!=self.base.sha256 for x in children))

    def test_stage_seeds_differ_but_quantization_shares_channel_seed(self):
        a=stream_seed(42,7,'screen',3.0,0,0);b=stream_seed(42,7,'validation',3.0,0,0)
        self.assertNotEqual(a,b);self.assertEqual(a,stream_seed(42,7,'screen',3.0,0,0))

    def test_delivery_dual_quant_and_cache(self):
        with tempfile.TemporaryDirectory() as d:
            ev=Evaluator(d,20261029,workers=2)
            for quant in ['10/8','9/7']:
                rows=ev.measure([self.base],[2.5],'smoke',32,quant=quant)[self.base.sha256]
                self.assertEqual(rows[0]['point']['information_bits'],32*128)
                self.assertEqual(rows[0]['point']['iterations_total'],32*27)
                before=ev.jobs_executed
                ev.measure([self.base],[2.5],'smoke',32,quant=quant)
                self.assertEqual(before,ev.jobs_executed)

    def test_paired_identical_curves_never_show_gain(self):
        rows=[]
        for snr,errors in [(3.0,4),(3.2,1)]:
            for i in range(40):
                rows.append(dict(identity=dict(family=i//10,batch=i%10),
                    point=dict(ebn0_db=snr,bit_errors=errors+(i%2 if snr==3 else 0),information_bits=128000)))
        result=bootstrap_gain(rows,rows,resamples=1000,seed=1,alpha=.01)
        self.assertEqual(result['gain_adjusted_ci_db'],[0.0,0.0])

    def test_exact_target_is_one_crossing_not_two(self):
        import numpy as np
        points=[dict(ebn0_db=x,ber=b,frame_errors=300) for x,b in [(3.5,2e-5),(3.6,1e-5),(3.7,5e-6)]]
        self.assertEqual(crossing(points,min_fe=200)['ebn0_db'],3.6)
        self.assertEqual(roots(np.array([3.5,3.6,3.7]),np.array([[2e-5,1e-5,5e-6]]))[0],3.6)

    def test_far_zero_errors_do_not_improve_target_ranking(self):
        points=[dict(ebn0_db=3.4,ber=2e-5,frame_errors=40,ber_standard_error_frame=2e-6),
                dict(ebn0_db=3.5,ber=8e-6,frame_errors=30,ber_standard_error_frame=1e-6)]
        a=target_rank(points)
        b=target_rank(points+[dict(ebn0_db=3.8,ber=0.,frame_errors=0,ber_standard_error_frame=0.)])
        self.assertEqual(a['score'],b['score'])
        self.assertGreaterEqual(a['score'],a['exploratory_crossing']['ebn0_db'])

    def test_unobserved_target_cannot_receive_a_good_refinement_rank(self):
        points=[dict(ebn0_db=3.4,ber=2e-5,frame_errors=40,ber_standard_error_frame=2e-6),
                dict(ebn0_db=3.8,ber=0.,frame_errors=0,ber_standard_error_frame=0.)]
        self.assertEqual(target_rank(points)['ranking_status'],'insufficient_training_statistics')

    def test_finalist_roles_retain_a_tail_balanced_alternative(self):
        rows=[dict(sha256='A',score=3.4,edges=97,tail_training=dict(fer=9e-5)),
              dict(sha256='B',score=3.5,edges=94,tail_training=dict(fer=7e-5)),
              dict(sha256='C',score=3.52,edges=98,tail_training=dict(fer=3.5e-5))]
        chosen=choose_alternatives(rows,94,4e-5)
        self.assertEqual([x['sha256'] for x in chosen],['A','B','C'])
        rows[0]['tail_training']['fer']=3e-5
        chosen=choose_alternatives(rows,94,4e-5)
        self.assertEqual(len(chosen),2)
        self.assertEqual(chosen[0]['selection_roles'],['primary_best','tail_balanced'])

    def test_paired_tail_confidence_sequence_handles_identical_and_zero_data(self):
        same=[dict(paired_counts=dict(both_fe=500,base_only_fe=0,candidate_only_fe=0))]
        result=paired_tail_bounds(same,.01)
        self.assertLess(result['FER_ratio_upper'],1.2)
        self.assertLess(result['FER_ratio_lower'],1)
        empty=[dict(paired_counts=dict(both_fe=0,base_only_fe=0,candidate_only_fe=0))]
        self.assertIsNone(paired_tail_bounds(empty,.01)['FER_ratio_upper'])

    def test_guarded_tail_alternative_retains_a_known_weight_preserving_option(self):
        rows=[dict(sha256='A',score=3.4,edges=97,distance_upper=9,tail_training=dict(fer=4e-5)),
              dict(sha256='B',score=3.5,edges=94,distance_upper=8,tail_training=dict(fer=7e-5)),
              dict(sha256='C',score=3.52,edges=98,distance_upper=13,tail_training=dict(fer=4.5e-5))]
        chosen=choose_alternatives(rows,94,4e-5,known_weight_floor=10)
        self.assertEqual([x['sha256'] for x in chosen],['A','B','C'])
        self.assertEqual(chosen[-1]['selection_roles'],['tail_balanced'])

    def test_tail_bet_is_valid_for_null_joint_failure_distributions(self):
        rng=random.Random(17)
        for _ in range(1000):
            probabilities=[rng.random() for _ in range(4)];s=sum(probabilities)
            p00,p01,p10,p11=[x/s for x in probabilities]
            if p01+p11<1.2*(p10+p11):continue
            for lam in LAMBDAS:
                expected=p00+p01*(1-lam)+p10*(1+1.2*lam)+p11*(1+.2*lam)
                self.assertLessEqual(expected,1+1e-14)

    def test_pexit_iteration_argument_reaches_cached_model(self):
        calls=[]
        def convergence(base,rate,snr,max_iter=999,**kwargs):calls.append(max_iter);return snr>=3
        fp.pexit_threshold_from_key.cache_clear()
        with patch.object(fp,'pexit_converges',side_effect=convergence):
            fp.pexit_threshold_surrogate([[1,1],[1,0]],.5,max_iter=2)
            fp.pexit_threshold_surrogate([[1,1],[1,0]],.5,max_iter=7)
        self.assertEqual(set(calls),{2,7});fp.pexit_threshold_from_key.cache_clear()

    def test_annealing_retains_best_when_last_uphill_move_is_accepted(self):
        class Rng:
            def __init__(self,*args):pass
            def shuffle(self,x):pass
            def choice(self,x):return list(x)[-1]
            def randrange(self,*args):return 0
            def random(self):return 0.0
        previous=profiles.SEARCH_PROFILE;profiles.set_search_profile('standard')
        try:
            with patch.object(fp.random,'Random',Rng),patch.object(fp,'lift_proxy_score',side_effect=[(0.,0,0,0.),(1.,0,1,0.)]):
                result=fp.lift_greedy_sa([[1]],2,1,1,1)
            self.assertEqual(result,{(0,0):1})
        finally:profiles.set_search_profile(previous)

    def test_profile_penalties_are_reachable_for_intended_modes(self):
        previous=profiles.SEARCH_PROFILE
        try:
            profiles.set_search_profile('r12_latency_balanced')
            self.assertTrue(mode_settings.r12_finite_scoring_enabled(fp.MODES[7]))
            self.assertFalse(mode_settings.r12_finite_scoring_enabled(fp.MODES[10]))
            profiles.set_search_profile('r12_mode7_floor_latency')
            self.assertTrue(mode_settings.r12_finite_scoring_enabled(fp.MODES[7]))
            self.assertFalse(mode_settings.r12_finite_scoring_enabled(fp.MODES[8]))
        finally:profiles.set_search_profile(previous)


if __name__=='__main__':unittest.main()
