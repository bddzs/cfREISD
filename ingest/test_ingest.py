"""Run with python3 -m unittest discover -s ingest -p test_ingest.py."""
import gzip
import hashlib
import json
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch
import full_samples as full


def sam(name, flags, chrom, pos, mq=60, cigar="50M", extra=""):
    return f"{name}\t{flags}\t{chrom}\t{pos}\t{mq}\t{cigar}\t=\t1\t0\t*\t*{extra}\n"


class FullPanelTests(unittest.TestCase):
    def test_roster_and_downloads(self):
        full.check_catalog()
        self.assertEqual(sum(int(r["bytes"]) for r in full.SOURCES),30635477471)
        self.assertEqual({s["sample_id"] for s in full.SAMPLES if s["assembly"]=="mm10"},
                         {"SRR30972008","SRR30972011","SRR30972015"})

    def test_read_to_fragment(self):
        size={"chr1":1000}
        p=[sam("a",99,"mm10|chr1",11),sam("a",147,"mm10|chr1",101)]
        self.assertEqual(full.pair_interval(p,"mm10",size),("chr1",10,150))
        for second in [
            sam("a",147,"hg38|chr1",101),sam("a",147,"mm10|chr1",101,mq=29),
            sam("a",147+1024,"mm10|chr1",101),sam("a",147+512,"mm10|chr1",101),
            sam("a",147,"mm10|chr1",101,cigar="47M3S"),sam("a",147,"mm10|chr1",101,extra="\tSA:Z:x"),
            sam("a",99,"mm10|chr1",101)
        ]:
            self.assertIsNone(full.pair_interval([p[0],second],"mm10",size))
        self.assertIsNone(full.pair_interval([p[0]],"mm10",size))

    def test_integrity(self):
        with tempfile.TemporaryDirectory() as temp:
            f=Path(temp)/"data"
            f.write_bytes(b"x"*(16<<20)+b"y"*3)
            h1=hashlib.md5(b"x"*(16<<20)).digest()
            h2=hashlib.md5(b"yyy").digest()
            etag=hashlib.md5(h1+h2).hexdigest()+"-2"
            for ref in (etag,full.sha(f,"md5")):
                self.assertEqual(full.check_source(f,{"bytes":f.stat().st_size,"source_digest":ref}),full.sha(f))
            with self.assertRaises(ValueError):
                full.check_source(f,{"bytes":f.stat().st_size,"source_digest":"0"*32+"-2"})

    def test_bgzf_input(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/"input.gz"
            with gzip.open(p,"wt") as f:
                f.writelines(["chr1\t0\t9\t40\t+\n"]*2200+["chr1\t8\t10\t29\t-\n","chrM\t0\t2\t44\t+\n"])
            self.assertEqual(len(list(full.finale_rows(p,{"chr1":10}))),2200)
            with gzip.open(p,"wt") as f:
                f.write("chr1\t8\t11\t40\t-\n")
            with self.assertRaises(ValueError):
                list(full.finale_rows(p,{"chr1":10}))

    def test_activation_failure_and_resume(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            original=root/"old"
            original.mkdir()
            (root/"current").symlink_to(original)
            count=0
            def prepare(stage,cache,raw,sample,*args):
                nonlocal count
                count+=1
                if count==16:
                    raise OSError("forced I/O error")
                return {"sample_id":sample["sample_id"],"assembly":sample["assembly"],"fragment_count":3000}
            with patch.object(shutil,"disk_usage",return_value=shutil._ntuple_diskusage(200<<30,10<<30,190<<30)),patch.object(full,"require_tools"),patch.object(full,"validate_fasta",return_value="xyz"),patch.object(full,"fetch_source",return_value="z"),patch.object(full,"prepare_sample",side_effect=prepare):
                with self.assertRaises(OSError):
                    full.install(root,{"hg38":original,"mm10":original},2,False)
                self.assertEqual((root/"current").resolve(),original)
                full.install(root,{"hg38":original,"mm10":original},2,False)
                panel=json.loads((root/"current/manifest.json").read_text())["samples"]
                self.assertEqual(len(panel),21)

    @unittest.skipUnless(all(shutil.which(k) for k in ("bwa","samtools","bgzip","tabix")),"alignment tools missing")
    def test_native_alignment_and_tabix(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            rng=random.Random(31)
            genomes={a:"".join(rng.choices("ACGT",k=16000)) for a in ("hg38","mm10")}
            fastas={a:root/(a+".fa") for a in genomes}
            fq=[root/"1.fq",root/"2.fq"]
            for a,path in fastas.items():
                path.write_text(">chr1\n"+genomes[a]+"\n")
            trans=str.maketrans("ACGT","TGCA")
            with fq[0].open("w") as left, fq[1].open("w") as right:
                for i,(a,pos) in enumerate([("mm10",100),("mm10",100),("mm10",400),("hg38",100)]):
                    rs=genomes[a]
                    r1,r2=rs[pos:pos+75],rs[pos+110:pos+185][::-1].translate(trans)
                    for f,seq in [(left,r1),(right,r2)]:
                        f.write(f"@pair{i}\n{seq}\n+\n"+"I"*len(seq)+"\n")
            prefix=full.bwa_index(root,fastas,{a:full.sha(f) for a,f in fastas.items()})
            output=root/"test.bed.gz"
            rows=full.align_rows(prefix,fq,{"sample_id":"test","assembly":"mm10"},root,1)
            self.assertEqual(full.build_bed(output,rows,True,root),2)
            self.assertEqual(subprocess.check_output(["tabix",str(output),"chr1"],text=True).splitlines(),
                             ["chr1\t100\t285","chr1\t400\t585"])


if __name__=="__main__":
    unittest.main()
