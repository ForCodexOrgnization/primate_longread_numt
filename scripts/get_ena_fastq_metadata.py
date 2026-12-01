#!/usr/bin/env python3
"""Verify authoritative ENA FASTQ metadata with bounded retries and a durable cache.

Stdout is exactly: MD5 TAB bytes TAB official_url. Cache entries are never
accepted unless accession, selected URL, checksum, and size pass validation.
A successful ENA response is written atomically; transient network failures do
not overwrite valid cache data.
"""
import argparse
import json
import os
import re
import sys
import time
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen


def normalize_url(url):
    return url.removeprefix("https://").removeprefix("http://")


def verified_entry(record, run, index, url):
    if not isinstance(record, dict) or record.get("run_accession") != run:
        raise ValueError("ENA metadata: accession mismatch")
    urls = (record.get("fastq_ftp") or "").split(";")
    md5s = (record.get("fastq_md5") or "").split(";")
    sizes = (record.get("fastq_bytes") or "").split(";")
    if not (len(urls) == len(md5s) == len(sizes)) or not urls:
        raise ValueError("ENA metadata: unequal URL/MD5/size list lengths")
    i = index - 1
    if i < 0 or i >= len(urls):
        raise ValueError("ENA metadata: FASTQ index out of range")
    official_url = urls[i].strip()
    if not official_url.startswith("ftp.sra.ebi.ac.uk/vol1/fastq/"):
        raise ValueError("ENA metadata: unexpected official FASTQ host/path")
    if normalize_url(url) != official_url:
        raise ValueError(f"ENA URL mismatch: {normalize_url(url)!r} != {official_url!r}")
    md5 = md5s[i].strip().lower()
    size = sizes[i].strip()
    if not re.fullmatch(r"[0-9a-f]{32}", md5) or not size.isdigit() or int(size) <= 0:
        raise ValueError("ENA metadata: invalid checksum or file size")
    return md5, size, official_url


def fetch_record(run, timeout):
    query = urlencode({
        "accession": run,
        "result": "read_run",
        "fields": "run_accession,fastq_ftp,fastq_md5,fastq_bytes",
        "format": "json",
    })
    api = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + query
    with urlopen(api, timeout=timeout) as response:
        records = json.load(response)
    if not isinstance(records, list) or len(records) != 1:
        raise ValueError("ENA metadata: unexpected record count")
    return records[0]


def get_metadata(run, index, url, cache_dir=None, attempts=3, timeout=45,
                 sleep=time.sleep, fetch=fetch_record):
    cache = Path(cache_dir) / f"{run}.ena_fastq_metadata.json" if cache_dir else None
    if cache is not None and cache.is_file():
        try:
            record = json.loads(cache.read_text())
            result = verified_entry(record, run, index, url)
        except (OSError, ValueError, TypeError, json.JSONDecodeError) as exc:
            # Reject suspicious cache rather than silently fetching and replacing it.
            raise ValueError(f"ENA metadata: invalid existing cache {cache}: {exc}") from exc
        print(f"[ENA METADATA] validated cached record {cache}", file=sys.stderr)
        return result

    for attempt in range(1, attempts + 1):
        try:
            record = fetch(run, timeout)
            result = verified_entry(record, run, index, url)
            if cache is not None:
                cache.mkdir(parents=True, exist_ok=True)
                target = cache / f"{run}.ena_fastq_metadata.json"
                temp = target.with_name(target.name + f".{os.getpid()}.tmp")
                try:
                    with temp.open("w") as fh:
                        json.dump(record, fh, sort_keys=True)
                        fh.write("\n")
                        fh.flush()
                        os.fsync(fh.fileno())
                    os.replace(temp, target)
                finally:
                    if temp.exists():
                        temp.unlink()
                print(f"[ENA METADATA] cached verified record {target}", file=sys.stderr)
            return result
        except HTTPError as exc:
            print(f"[ENA METADATA] HTTP failure {attempt}/{attempts}: {exc.code}", file=sys.stderr)
            if exc.code not in (408, 429, 500, 502, 503, 504) or attempt == attempts:
                raise RuntimeError(f"ENA metadata HTTP {exc.code}") from exc
            sleep(min(60, 10 * 2 ** (attempt - 1)))
        except (URLError, TimeoutError, ConnectionError, OSError) as exc:
            print(f"[ENA METADATA] transient request failure {attempt}/{attempts}: {exc}",
                  file=sys.stderr)
            if attempt == attempts:
                raise RuntimeError(f"ENA metadata unavailable after {attempts} attempts") from exc
            sleep(min(60, 10 * 2 ** (attempt - 1)))
    raise RuntimeError("ENA metadata: exhausted retries")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True)
    ap.add_argument("--index", type=int, required=True)
    ap.add_argument("--url", required=True)
    ap.add_argument("--cache-dir", default=None)
    ap.add_argument("--attempts", type=int, default=3)
    ap.add_argument("--timeout", type=float, default=45)
    args = ap.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9._-]+", args.run):
        ap.error("invalid run accession")
    if args.attempts < 1 or args.timeout <= 0:
        ap.error("attempts must be >=1 and timeout must be >0")
    try:
        md5, size, official_url = get_metadata(
            args.run, args.index, args.url, args.cache_dir, args.attempts, args.timeout)
    except (RuntimeError, ValueError) as exc:
        print(f"[ENA METADATA ERROR] {exc}", file=sys.stderr)
        raise SystemExit(1)
    print(f"{md5}\t{size}\t{official_url}")


if __name__ == "__main__":
    main()
