from pathlib import Path
import gzip
import hashlib
import io
import json
import sys
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from repro.common import child, fresh_directory, load_config
from repro.acquire import verify, fetch, manifest
from repro.dose_math import response, fit_response, absolute_ic50
from repro.rnaseq import prepare, selected_samples, degmask


class IntegrityTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name)
    def tearDown(self):self.temp.cleanup()
    def row(self,data,path='sample.bin'):
        return {'path':path,'url':'https://example.org/'+path,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()}
    def test_traversal_and_cross_platform_absolute_paths(self):
        for path in ['../outside','/outside','C:/outside','folder\\file']:
            with self.subTest(path=path),self.assertRaises(ValueError):child(self.root,path)
    def test_fresh_outputs_preserve_original(self):
        path=fresh_directory(self.root/'run');(path/'keep').write_text('original')
        with self.assertRaises(FileExistsError):fresh_directory(path)
        self.assertEqual((path/'keep').read_text(),'original')
    def test_size_sha_and_git_blob_checks(self):
        data=b'public test data';p=self.root/'file';p.write_bytes(data);row=self.row(data)
        row['git_blob_sha1']=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
        self.assertEqual(verify(p,row)['status'],'verified')
        p.write_bytes(b'x'*len(data))
        with self.assertRaisesRegex(ValueError,'SHA256'):verify(p,row)
    def test_gzip_crc_checked_even_when_outer_hash_matches(self):
        data=bytearray(gzip.compress(b'hello'));data[-8]^=1;p=self.root/'bad.gz';p.write_bytes(data)
        with self.assertRaises((OSError,EOFError)):verify(p,self.row(data,'bad.gz'))
    def test_verified_cache_never_downloads_or_overwrites(self):
        data=b'existing';(self.root/'sample.bin').write_bytes(data)
        with patch('urllib.request.urlopen') as mock:
            result=fetch({'files':[self.row(data)]},self.root)
        mock.assert_not_called();self.assertEqual(result[0]['status'],'verified')
    def test_bad_cache_is_preserved(self):
        (self.root/'sample.bin').write_bytes(b'bad')
        result=fetch({'files':[self.row(b'correct')]},self.root)
        self.assertEqual(result[0]['status'],'failed');self.assertEqual((self.root/'sample.bin').read_bytes(),b'bad')
    def test_download_writes_only_verified_content(self):
        data=b'download content'
        with patch('urllib.request.urlopen',return_value=io.BytesIO(data)):
            result=fetch({'files':[self.row(data)]},self.root,attempts=1)
        self.assertEqual(result[0]['status'],'verified');self.assertEqual((self.root/'sample.bin').read_bytes(),data)
        self.assertEqual(list(self.root.glob('*.part')),[])
    def test_failed_download_leaves_no_final_file(self):
        with patch('urllib.request.urlopen',return_value=io.BytesIO(b'wrong')):
            result=fetch({'files':[self.row(b'right')]},self.root,attempts=1)
        self.assertEqual(result[0]['status'],'failed');self.assertFalse((self.root/'sample.bin').exists())
    def test_budget_and_duplicate_manifest(self):
        row=self.row(b'abc')
        with self.assertRaises(ValueError):fetch({'files':[row]},self.root,max_bytes=2)
        p=self.root/'manifest.json';p.write_text(json.dumps({'files':[row,row]}))
        with self.assertRaises(ValueError):manifest(p)
    def test_configuration_rejects_output_path_in_names(self):
        p=self.root/'config.json';p.write_text(json.dumps({'adapter':'cytosolquant','source':{'anchor_figure':'Figure1'},'sequences':[{'name':'../outside'}]}))
        with self.assertRaises(ValueError):load_config(p)


class NumericalTests(unittest.TestCase):
    def test_logistic_fit_and_absolute_ic50_definition(self):
        x=np.geomspace(.01,100,60);true=np.array([.12,np.log(2.5),1.3]);y=response(true,x)
        fit=fit_response(x,y)
        self.assertTrue(np.allclose(response(fit,x),y,atol=1e-7))
        self.assertAlmostEqual(float(response(fit,np.array([absolute_ic50(fit)]))[0]),.5,places=8)
        self.assertIsNone(absolute_ic50([.6,0,1]))
    def test_invalid_doses_rejected(self):
        for dose in [[0,1,2],[1,1,1]]:
            with self.assertRaises(ValueError):fit_response(dose,[.9,.5,.1])
    def test_deg_thresholds_are_strict(self):
        tab=pd.DataFrame({'log2FoldChange':[1,1.01,-2,2],'pvalue':[.001,.001,.01,.001],'padj':[.01,.01,.01,.1]})
        self.assertEqual(degmask(tab,1,.1,.01).tolist(),[False,True,False,False])
    def test_integer_gene_input_and_sample_alignment(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            pd.DataFrame({'sample':['s2','s1'],'group':['B','A'],'chemistry':['B','A'],'dose_mgkg':[1,0],'animal_group_code':['B','A'],'primary_model':['true','false']}).to_csv(root/'samples.csv',index=False)
            pd.DataFrame({'s1':[10,0],'s2':[11,1]},index=['target','low']).to_csv(root/'counts.csv')
            cfg={'_config_dir':root,'samples':'samples.csv','input':{'format':'gene_counts','counts_file':'counts.csv'},'target':{'gene_id':'target'},'filter':{'min_count':5,'min_samples':2}}
            counts,md,_=prepare(cfg,root,root/'prepared')
            self.assertEqual(counts.columns.tolist(),['s2','s1']);self.assertEqual(counts.index.tolist(),['target']);self.assertEqual(md.primary_model.tolist(),[True,False])
            pd.DataFrame({'s1':[1.5],'s2':[2]},index=['target']).to_csv(root/'counts.csv')
            with self.assertRaisesRegex(ValueError,'integer'):prepare(cfg,root,root/'invalid')


if __name__=='__main__':unittest.main()
