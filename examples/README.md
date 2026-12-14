# Examples

Tiny inputs and the expected outputs of `fp-pbwt-bcf`, to check an installation in a second.

| file | content |
|---|---|
| `panel.bcf` | simulated panel: 80 haplotypes (40 diploid samples) x 600 sites |
| `query.bcf` | 10 query haplotypes over the same 600 sites |
| `expected_external_smem.txt` | `-q query.bcf fillpar panel.bcf`: set-maximal matches of the queries against the panel |
| `expected_external_L100.txt` | `-q query.bcf -L 100 fillpar panel.bcf`: maximal matches of length >= 100 |
| `expected_internal_S.txt` | `-S fillpar panel.bcf`: set-maximal matches inside the panel |
| `expected_internal_L100.txt` | `-L 100 fillpar panel.bcf`: maximal matches inside the panel of length >= 100 |

Run everything from the repository root after `make`:

```bash
bash examples/run.sh
```

Every output line is `MATCH<TAB>hapA<TAB>hapB<TAB>start<TAB>end<TAB>len`; haplotype `2*s+a` is allele `a` of sample `s`,
`start`/`end` are 0-based site indices (`end` exclusive).
The inputs were produced by `experiments/data/simulate_panel.py --haplotypes 80 --queries 10 --sites 600 --segment 0.3 --query-sizes 10 --seed 42`.
