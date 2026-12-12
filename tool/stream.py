#!/usr/bin/env python3
"""Manifest and compressed FASTQ I/O. Mapping is implemented in mapper.cpp."""
import csv
import fcntl
import gzip
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def records(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rb') as f:
        while True:
            h = f.readline()
            if not h:
                return
            s = f.readline().rstrip(b'\r\n').upper()
            plus = f.readline()
            q = f.readline().rstrip(b'\r\n')
            if not s or not h.startswith(b'@') or not plus.startswith(b'+') or len(s) != len(q):
                raise ValueError('Invalid FASTQ record in ' + str(path))
            yield h[1:].split()[0], s, q


def feed(out, files, tech):
    buf = bytearray()
    if tech == 'illumina':
        for a, b in zip(records(files[0]), records(files[1]), strict=True):
            buf.extend(b'\t'.join((a[0], a[1], a[2], b[0], b[1], b[2])) + b'\n')
            if len(buf) >= 1048576:
                out.write(buf)
                buf.clear()
    else:
        for a in records(files[0]):
            buf.extend(b'\t'.join(a) + b'\n')
            if len(buf) >= 1048576:
                out.write(buf)
                buf.clear()
    if buf:
        out.write(buf)


def main():
    if len(sys.argv) != 5:
        raise SystemExit('usage: run.sh ref.fa manifest.tsv out.sam threads')
    ref, manifest, output, nt = sys.argv[1:]
    nt = max(1, int(nt))
    with open(manifest, newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    if len(rows) != 1 or rows[0]['tech'] not in ('illumina', 'ont', 'hifi'):
        raise ValueError('Expected one illumina, ont, or hifi sample')
    tech = rows[0]['tech']
    files = [Path(manifest).resolve().parent / x for x in rows[0]['files'].split(',')]
    if len(files) != (2 if tech == 'illumina' else 1):
        raise ValueError('Unexpected number of FASTQ files')
    binary = Path(__file__).resolve().parent / 'seedweave'
    # The producer uses one core; all C++ parallel regions use the other cores.
    args = [str(binary), ref, tech, output, str(max(1, nt - 1))]
    env = dict(os.environ, OMP_NUM_THREADS=str(max(1, nt - 1)), OMP_DYNAMIC='FALSE')
    if nt == 1:
        # Serialize decompression and mapping when only one CPU is authorized.
        with tempfile.TemporaryFile() as f:
            feed(f, files, tech)
            f.seek(0)
            subprocess.run(args, stdin=f, env=env, check=True)
    else:
        p = subprocess.Popen(args, stdin=subprocess.PIPE, env=env, bufsize=1048576)
        try:
            fcntl.fcntl(p.stdin.fileno(), fcntl.F_SETPIPE_SZ, 1048576)
        except OSError:
            pass
        try:
            feed(p.stdin, files, tech)
            p.stdin.close()
        except BaseException:
            p.terminate()
            p.wait()
            raise
        if p.wait():
            raise SystemExit(p.returncode)


if __name__ == '__main__':
    main()
