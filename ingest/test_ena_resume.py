import hashlib
from contextlib import redirect_stdout
from io import StringIO
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import full_samples as fs


class ResumeTest(unittest.TestCase):
    data = b"original paired read archive"
    row = {
        "sample_id":"SRR5875026", "file_type":"FASTQ_R1",
        "url":"https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR587/006/SRR5875026/SRR5875026_1.fastq.gz",
        "source_digest_type":"MD5", "source_digest":hashlib.md5(data).hexdigest(), "bytes":str(len(data))
    }
    def setUp(self):
        quiet = redirect_stdout(StringIO())
        quiet.__enter__()
        self.addCleanup(quiet.__exit__, None, None, None)
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.raw = Path(self.tmp.name)
        self.final = self.raw / fs.file_name(self.row)
        self.part = self.raw / (self.final.name + ".part")

    @patch.object(fs.time, "sleep", return_value=None)
    def test_empty_reply_then_partial_then_ftp(self, sleep):
        self.part.write_bytes(self.data[:3])
        attempts = []
        def transfer(command):
            attempts.append(command[-1].split(":")[0])
            offset = self.part.stat().st_size
            self.assertIn("--continue-at", command)
            if len(attempts)==1:
                self.assertEqual(offset,3)
                code = 52
            elif len(attempts)==2:
                self.assertEqual(offset,3)
                with self.part.open("ab") as out: out.write(self.data[3:12])
                code = 18
            else:
                self.assertEqual(offset,12)
                with self.part.open("ab") as out: out.write(self.data[12:])
                code = 0
            return subprocess.CompletedProcess(command,code)
        with patch.object(fs.subprocess,"run",side_effect=transfer):
            digest=fs.fetch_source(self.raw,self.row)
        self.assertEqual(attempts,["https","https","ftp"])
        self.assertEqual(digest,hashlib.sha256(self.data).hexdigest())
        with patch.object(fs.subprocess,"run",side_effect=AssertionError("refetched valid file")):
            self.assertEqual(digest,fs.fetch_source(self.raw,self.row))
        self.assertFalse(self.part.exists())

    def test_invalid_digest_not_accepted(self):
        self.part.write_bytes(b"x"*len(self.data))
        with patch.object(fs.subprocess,"run",side_effect=AssertionError("request not expected")):
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                fs.fetch_source(self.raw,self.row)
        self.assertFalse(self.final.exists())
        self.assertTrue(self.part.exists())

    @patch.object(fs.time, "sleep", return_value=None)
    def test_persistent_empty_reply_is_bounded(self, sleep):
        self.part.write_bytes(self.data[:2])
        with patch.object(fs.subprocess,"run",side_effect=lambda cmd:subprocess.CompletedProcess(cmd,52)) as run:
            with self.assertRaises(subprocess.CalledProcessError):
                fs.fetch_source(self.raw,self.row)
        self.assertEqual(run.call_count, 6)
        self.assertFalse(self.final.exists())
        self.assertEqual(self.part.read_bytes(), self.data[:2])
