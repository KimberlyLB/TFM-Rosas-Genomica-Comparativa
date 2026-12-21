import sys,tempfile,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import rosa_tfm as r
class TestTFM(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.p=Path(self.tmp.name)
    def tearDown(self):self.tmp.cleanup()
    def write(self,name,text):
        f=self.p/name;f.write_text(text);return f
    def test_n50(self):
        self.assertEqual(r.n50([10,5,2]),(10,1))
        self.assertEqual(r.n50([7,6,2]),(6,2))
    def test_qc_split_internal_and_terminal(self):
        g=self.write('g.fa','>chr\nNNNNACGTNNNNACGTNNNN\n')
        ans=r.qc(g,4,4)
        self.assertEqual((ans['records'],ans['fragments'],ans['n50_fragment']),(1,2,4))
        self.assertEqual(ans['gc_pct'],50)
        self.assertEqual(ans['n_pct'],60)
    def test_duplicate_ids(self):
        g=self.write('g.fa','>a\nAAA\n>a\nAAA\n')
        with self.assertRaises(ValueError):list(r.fasta(g))
    def test_gff(self):
        g=self.write('genome.fa','>c\nACGTACGTACGT\n')
        gff=self.write('test.gff3','##gff-version 3\nc\ts\tCDS\t1\t3\t.\t+\t0\tID=a\nc\ts\tCDS\t1\t13\t.\t+\t1\tID=b\n')
        cds=self.write('cds.fa','>a\nGCT\n>b\nAAAN\n')
        prot=self.write('prot.fa','>a\nA\n>b\nX\n')
        a=r.annotation_qc(g,gff,cds,prot)
        self.assertEqual(a['gff_issues']['out_of_bounds'],1);self.assertEqual(a['cds_non_multiple_3'],1)
    def test_compare_codon(self):
        f=self.write('a.fa','>OB\nGCTAGC---AAA\n>BT\nGCCAACTTTANN\n')
        s,rows=r.compare_alignment(f,'OB','BT',True)
        self.assertEqual(s['evaluable_positions'],6);self.assertEqual(s['base_differences'],2)
        self.assertEqual(s['effect_counts'],{'synonymous':1,'amino_acid_change':1})
        self.assertEqual(s['gap_units'],1);self.assertEqual(s['ambiguous_units'],1)
    def test_partial_gap_rejected(self):
        f=self.write('a.fa','>OB\nGCT\n>BT\nGC-\n')
        with self.assertRaises(ValueError):r.compare_alignment(f,'OB','BT',True)
    def test_concat(self):
        inp=self.p/'in';inp.mkdir();(inp/'g.fa').write_text('>a\nACGT\n>b\nATGT\n>c\nATGT\n>d\nACGT\n')
        a=r.concatenate(inp,['a','b','c','d'],self.p/'out',.9,4,.2,1)
        self.assertEqual((a['loci'],a['sites']),(1,4))
        self.assertIn('1-4',(self.p/'out'/'partitions.txt').read_text())
    def test_busco(self):
        folders=[]
        for s in ['a','b']:
            folder=self.p/s;folder.mkdir();(folder/'group.fna').write_text('>x\nACGT\n');folders.append(f'{s}={folder}')
        a=r.busco_intersection(folders,self.p/'out');self.assertEqual(a['shared'],1)
    def test_rbh_ties(self):
        f=self.write('f.tsv','q\ts\t90\t90\t1\t90\t1\t90\t1e-20\t100\t100\t100\nq\tt\t90\t90\t1\t90\t1\t90\t1e-20\t100\t100\t100\n')
        rev=self.write('r.tsv','s\tq\t90\t90\t1\t90\t1\t90\t1e-20\t100\t100\t100\n')
        a=r.reciprocal(f,rev);self.assertEqual(a[0]['status'],'ambiguous_tie')
        self.assertEqual(a[1]['status'],'not_reciprocal')
if __name__=='__main__':unittest.main()
