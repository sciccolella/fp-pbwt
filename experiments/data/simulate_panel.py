#!/usr/bin/env python3
"""simulate_panel.py -- seeded synthetic haplotype panel and nested query sets (the inputs of the `smoke` and `small` profiles).

usage: simulate_panel.py --haplotypes M --queries Q --sites N --seed S --outdir DIR [--query-sizes 10,100,1000]

Haplotypes are mosaics of a few founder haplotypes (long copied segments, so that long and set-maximal matches of many lengths
exist) with a low mutation rate.  Writes DIR/panel.bcf (+ .csi) with M haplotypes (M/2 diploid samples) and DIR/q<k>.bcf for every
k of --query-sizes (the first k haplotypes of a pool of Q), all over the same N sites.  Same arguments and numpy version give the same genotypes (PCG64).
Needs: python3, numpy, bcftools (FP_BIN_BCFTOOLS or on PATH).  This generator is NOT the one of the paper's 150k panel
(that panel is deposited, see fetch_zenodo.sh); it only provides small, fast inputs.
"""
import argparse, os, shutil, subprocess, sys
import numpy as np


def mosaic(rng, nhap, nsites, founders, seglen, mu):
    nf = founders.shape[0]
    h = np.empty((nhap, nsites), dtype=np.uint8)
    for i in range(nhap):
        pos = 0
        while pos < nsites:
            seg = max(1, int(rng.exponential(seglen)))
            h[i, pos:pos + seg] = founders[rng.integers(nf), pos:pos + seg]
            pos += seg
    h ^= (rng.random(h.shape) < mu).astype(np.uint8)
    return h


def write_bcf(hap_by_site, path, bcftools, nsites_pos, index):
    """hap_by_site: (N, H) uint8 with H even; writes a phased diploid BCF through `bcftools view`."""
    n, nh = hap_by_site.shape
    ns = nh // 2
    p = subprocess.Popen([bcftools, "view", "-Ob", "-o", path], stdin=subprocess.PIPE)
    w = p.stdin
    w.write(b"##fileformat=VCFv4.2\n##contig=<ID=1,length=%d>\n" % (nsites_pos + 1))
    w.write(b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    w.write(("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join("S%d" % i for i in range(ns)) + "\n").encode())
    tmpl = np.empty((ns, 4), dtype=np.uint8)
    tmpl[:, 1] = ord("|"); tmpl[:, 3] = ord("\t")
    for k in range(n):
        tmpl[:, 0] = 48 + hap_by_site[k, 0::2]
        tmpl[:, 2] = 48 + hap_by_site[k, 1::2]
        w.write(b"1\t%d\t.\tA\tC\t.\t.\t.\tGT\t" % (k + 1) + tmpl.tobytes()[:-1] + b"\n")
    w.close()
    if p.wait() != 0:
        sys.exit("bcftools failed for " + path)
    if index:
        subprocess.check_call([bcftools, "index", "-f", path])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--haplotypes", type=int, required=True)
    ap.add_argument("--queries", type=int, required=True, help="size of the query pool (haplotypes)")
    ap.add_argument("--sites", type=int, required=True)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--query-sizes", default="10,100,1000")
    ap.add_argument("--founders", type=int, default=24)
    ap.add_argument("--segment", type=float, default=0.05, help="mean copied segment, as a fraction of the sites")
    ap.add_argument("--mutation", type=float, default=0.001)
    a = ap.parse_args()
    if a.haplotypes % 2 or a.queries % 2:
        sys.exit("--haplotypes and --queries must be even (diploid samples)")
    sizes = [int(x) for x in a.query_sizes.split(",") if x]
    if any(s % 2 or s > a.queries for s in sizes):
        sys.exit("query sizes must be even and <= --queries")
    bcft = os.environ.get("FP_BIN_BCFTOOLS") or shutil.which("bcftools")
    if not bcft or not os.access(bcft, os.X_OK):
        bcft = shutil.which("bcftools") or sys.exit("bcftools not found")
    os.makedirs(a.outdir, exist_ok=True)
    rng = np.random.Generator(np.random.PCG64(a.seed))
    freq = rng.beta(0.4, 0.8, size=a.sites)
    founders = (rng.random((a.founders, a.sites)) < freq).astype(np.uint8)
    seglen = max(2.0, a.segment * a.sites)
    panel = mosaic(rng, a.haplotypes, a.sites, founders, seglen, a.mutation)
    pool = mosaic(rng, a.queries, a.sites, founders, seglen, a.mutation)
    write_bcf(np.ascontiguousarray(panel.T), os.path.join(a.outdir, "panel.bcf"), bcft, a.sites, True)
    poolT = np.ascontiguousarray(pool.T)
    for s in sizes:
        write_bcf(np.ascontiguousarray(poolT[:, :s]), os.path.join(a.outdir, "q%d.bcf" % s), bcft, a.sites, False)
    print("simulated %d haplotypes x %d sites, queries %s, seed %d -> %s" % (a.haplotypes, a.sites, sizes, a.seed, a.outdir))


if __name__ == "__main__":
    main()
