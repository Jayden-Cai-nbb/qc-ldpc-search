"""Check training identity, frame statistics and elite survival under noisy screening."""
import json,math,sys,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from ldpc_family.search_resume import load_refined_rows,retain_precision_parents
from ldpc_family.search_precision import target_rank


class ResumeTests(unittest.TestCase):
    def fixture(self,root):
        points=[]
        for s,be in [(2.,5120),(2.1,1280)]:
            nf=1000000;var=(be*10-be*be/nf)/(nf-1)
            points.append(dict(ebn0_db=s,frames=nf,information_bits=256*nf,bit_errors=be,frame_errors=300,error_square_sum=be*10,ber=be/(256*nf),ber_standard_error_frame=math.sqrt(var/nf)/256))
        score=target_rank(points)
        manifest=dict(baseline=dict(sha256='base'),executable_sha256='exe',contract={'iterations':27},source_sha256={'measurement':'same'})
        row=dict(sha256='parent',points=points,score=score['score'],ranking_status=score['ranking_status'])
        (root/'run_manifest.json').write_text(json.dumps(manifest));(root/'refine_archive.json').write_text(json.dumps([row]))
        return manifest,row

    def load(self,path):return load_refined_rows(path,'base','exe',{'iterations':27},{'measurement':'same'},256)

    def test_compatible_training_score_is_reused_without_measurement(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);_,row=self.fixture(p);self.assertEqual(self.load(p)[0]['score'],row['score'])

    def test_changed_decoder_or_measurement_cannot_reuse_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);manifest,_=self.fixture(p);manifest['executable_sha256']='other';(p/'run_manifest.json').write_text(json.dumps(manifest))
            with self.assertRaises(ValueError):self.load(p)
            manifest['executable_sha256']='exe';manifest['source_sha256']['measurement']='changed';(p/'run_manifest.json').write_text(json.dumps(manifest))
            with self.assertRaises(ValueError):self.load(p)

    def test_wrong_bit_scope_and_manipulated_uncertainty_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);_,row=self.fixture(p);row['points'][0]['information_bits']*=2;(p/'refine_archive.json').write_text(json.dumps([row]))
            with self.assertRaises(ValueError):self.load(p)
            _,row=self.fixture(p);row['points'][0]['ber_standard_error_frame']=0;(p/'refine_archive.json').write_text(json.dumps([row]))
            with self.assertRaises(ValueError):self.load(p)

    def test_formal_validation_results_are_not_a_training_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);self.fixture(p);(p/'refine_archive.json').unlink();(p/'run_summary.json').write_text('{"primary_gain_db":99}')
            self.assertEqual(self.load(p),[])

    def test_target_best_parent_survives_a_non_refinement_generation(self):
        base=SimpleNamespace(sha256='base',edges=93,distance_upper=12)
        coarse=[SimpleNamespace(sha256=str(i),edges=93,distance_upper=12) for i in range(40)]
        precise=SimpleNamespace(sha256='precise',edges=98,distance_upper=13)
        refined={'precise':dict(item=precise,score=2.7)}
        result=retain_precision_parents(coarse+[precise],refined,base,28)
        self.assertIn(precise,result);self.assertIs(result[0],base);self.assertEqual(len(result),28)
        self.assertEqual(len({x.sha256 for x in result}),len(result))


if __name__=='__main__':unittest.main()
