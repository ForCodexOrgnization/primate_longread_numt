#!/usr/bin/env python3
"""Offline checks for ENA metadata caching/retry and explicit blocked-run recovery."""
import json
import tempfile
import unittest
from pathlib import Path
from urllib.error import URLError

from scripts.get_ena_fastq_metadata import get_metadata
from scripts.recover_blocked_downloads import recover


RUN="SRR27194643"
URL="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR271/043/SRR27194643/SRR27194643_1.fastq.gz"
RECORD={"run_accession":RUN,"fastq_ftp":URL.removeprefix("https://"),
        "fastq_bytes":"74200719030","fastq_md5":"e8fd5a5c2b8948fc9d4327ae4ed197aa"}


class ENARecoveryTests(unittest.TestCase):
    def test_retry_timeout_then_cache_official_record(self):
        with tempfile.TemporaryDirectory() as d:
            seen=[]
            def fake_fetch(run, timeout):
                seen.append(run)
                if len(seen)<3:
                    raise URLError("temporary timeout")
                return RECORD
            result=get_metadata(RUN,1,URL,d,attempts=3,timeout=1,
                                sleep=lambda _:None,fetch=fake_fetch)
            self.assertEqual(result[:2],("e8fd5a5c2b8948fc9d4327ae4ed197aa","74200719030"))
            self.assertEqual(len(seen),3)
            self.assertTrue((Path(d)/f"{RUN}.ena_fastq_metadata.json").exists())
            result2=get_metadata(RUN,1,URL,d,
                fetch=lambda *_:self.fail("should use verified cached metadata"))
            self.assertEqual(result,result2)

    def test_wrong_url_rejected_even_when_cached(self):
        with tempfile.TemporaryDirectory() as d:
            (Path(d)/f"{RUN}.ena_fastq_metadata.json").write_text(json.dumps(RECORD))
            with self.assertRaises(ValueError):
                get_metadata(RUN,1,URL.replace("_1.fastq.gz","_2.fastq.gz"),d,
                    fetch=lambda *_:self.fail("must not fetch after cache mismatch"))

    def test_bad_response_is_not_cached(self):
        with tempfile.TemporaryDirectory() as d:
            bad={**RECORD,"fastq_md5":"not_an_md5"}
            with self.assertRaises(ValueError):
                get_metadata(RUN,1,URL,d,fetch=lambda *_:bad,sleep=lambda _:None)
            self.assertEqual(list(Path(d).iterdir()),[])

    def test_legacy_recovery_only_403_and_metadata_78(self):
        state={"jobs":{
            "align:SRR1":{"status":"BLOCKED_REMOTE_403","attempts":4,"last_error":"ENA_HTTP_403"},
            "align:SRR2":{"status":"BLOCKED_FAILURE","attempts":1,"last_error":"FAILED:78","last_exit_code":78},
            "align:SRR3":{"status":"BLOCKED_FAILURE","attempts":1,"last_error":"FAILED:76","last_exit_code":76},
            "align:SRR4":{"status":"DONE","attempts":1},
        }}
        recover(state,apply=False)
        self.assertEqual(state["jobs"]["align:SRR1"]["status"],"BLOCKED_REMOTE_403")
        recover(state,apply=True)
        self.assertEqual(state["jobs"]["align:SRR1"]["status"],"PENDING")
        self.assertEqual(state["jobs"]["align:SRR1"]["attempts"],0)
        self.assertEqual(state["jobs"]["align:SRR2"]["status"],"PENDING")
        self.assertEqual(state["jobs"]["align:SRR3"]["status"],"BLOCKED_FAILURE")
        self.assertEqual(state["jobs"]["align:SRR4"]["status"],"DONE")


if __name__=="__main__":
    unittest.main()
