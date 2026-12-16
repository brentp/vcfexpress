# Examples

This contains a set of examples of how to use vcfexpress. Each prelude (`-p`) file defines functions or
variables that are then available to the `-e`, `-s`, and `-t` expressions. See [js-api.md](../js-api.md) for
the full API.

We welcome additional contributions!

| File | Provides |
|---|---|
| [`hwe.js`](hwe.js) | `hwe(variant)`, `hwe_alts(genotypes)`: Hardy-Weinberg chi-square p-value |
| [`gl_prob.js`](gl_prob.js) | `GT_prob(sample)`, `genotype_prob(GL, alts)`: posterior probability of the called genotype |
| [`set-id-to-chrom-start-ref-alt.js`](set-id-to-chrom-start-ref-alt.js) | `set_id(variant)`: set ID to `chrom-pos-REF-ALT` |
| [`sample-groups.js`](sample-groups.js) | `samplesOfInterest`, `sampleIndexes`, `otherSamples`, `all_none(fn, group, values)` |
| [`../scripts/csq.js`](../scripts/csq.js) | `parse_description`, `CSQS`, `CSQ`, `NUMBER_FIELDS`: VEP/SnpEff annotation parsing |

<details>
<summary>Test for Hardy-Weinberg Equilibrium</summary>

Here we filter out variants that are out of HWE (have a low p-value)

```bash
vcfexpress filter -p examples/hwe.js -e "hwe(variant) > 0.05" $vcf -o variants-in-hwe.bcf
```

`hwe(variant)` returns `null` for multi-allelic sites and for sites where every genotype is missing, and
`null > 0.05` is `false`, so those sites are dropped. Missing genotypes (`./.`, `0/.`) are excluded from the
counts. Haploid calls are not handled specially, so on chrX/chrY a haploid alt (`1`) is counted as a het.

</details>

<details>
<summary>Filter variants on calculated per-sample posterior genotype probability</summary>

We can use genotype likelihoods to get a posterior probability for each genotype -- and therefore for the
called genotype. We then filter to variants with a high (0.95+) probability of the called genotype.
Here we require only that `any` samples meet that threshold.

The relevant JavaScript code in the functions loaded is:

```js
    // ... see full code in examples/gl_prob.js
    // Compute sum of all likelihoods
    let sum_L = 0;
    for (let i = 0; i < GL.length; i++) {
        sum_L += 10 ** GL[i];
    }

    // Compute probability for the requested index (0-based)
    return (10 ** GL[alts]) / sum_L;
```

Which gives scaled probabilities that sum to 1 across possible genotypes and returns the probability for the called genotype.
`GT_prob` returns `0` for missing genotypes and for missing or non-finite GL values. It indexes GL by `alts`, so it
is only meaningful for bi-allelic sites.

```bash
vcfexpress filter \
    -p examples/gl_prob.js \
    -e 'any(sm => GT_prob(sm) > 0.95, variant.samples(["GL"]))' \
    $vcf
```

Note that in cases like this where we access all samples for a given variant, `variant.samples()` will be much faster
than calling `variant.sample()` for each sample iteratively. Using `variant.format("GL")` can be even faster, as it
returns zero-copy `Float32Array` views directly.

</details>

<details>
<summary>Set the ID field of a variant</summary>

We can set the ID field of the variant. Here we use the following JavaScript code in `examples/set-id-to-chrom-start-ref-alt.js` to do so:

```js
function set_id(variant) {
    const alt = variant.ALT[0];
    variant.id = `${variant.chrom}-${variant.pos}-${variant.REF}-${alt}`;
    return true;
}
```

Then we call as:

```bash
vcfexpress filter \
    -p examples/set-id-to-chrom-start-ref-alt.js \
    -e "set_id(variant)" \
    examples/trio.vcf.gz -o set.vcf.gz
```

and the output looks like:

```
$ zcat set.vcf.gz | grep -v ^## | cut -f 1-5 | head
#CHROM  POS     ID      REF     ALT
1       876499  1-876498-A-G    A       G
1       887560  1-887559-A-C    A       C
1       887801  1-887800-A-G    A       G
1       888639  1-888638-T-C    T       C
1       888659  1-888658-T-C    T       C
1       897325  1-897324-G-C    G       C
1       906272  1-906271-A-C    A       C
1       908823  1-908822-G-A    G       A
1       909238  1-909237-G-C    G       C
```

</details>

<details>
<summary>Filter output based on trio genotypes</summary>

Here, we extract sites where all samples are heterozygotes (with 1 alternate allele).

```bash
vcfexpress filter \
    -e "const gts = variant.genotypes; return gts[0].alts === 1 && gts[1].alts === 1 && gts[2].alts === 1;" \
    examples/trio.vcf.gz \
   | grep -v ^## | cut -f 9- | head
GT:DP:RO:AO     0/1:41:15:26    0/1:42:20:22    0/1:53:25:27
GT:DP:RO:AO     0/1:53:28:25    0/1:65:34:31    0/1:57:24:33
GT:DP:RO:AO     0/1:43:22:19    0/1:50:19:31    0/1:49:23:25
GT:DP:RO:AO     0/1:43:18:25    0/1:45:21:24    0/1:57:50:7
GT:DP:RO:AO     0/1:90:63:27    0/1:97:38:59    0/1:100:77:23
GT:DP:RO:AO     0/1:54:43:11    0/1:63:52:11    0/1:71:57:14
GT:DP:RO:AO     0/1:62:28:33    0/1:63:31:32    0/1:56:31:25
GT:DP:RO:AO     0/1:50:22:28    0/1:40:19:21    0/1:56:28:28
GT:DP:RO:AO     0/1:44:21:23    0/1:55:24:31    0/1:38:13:25
GT:DP:RO:AO     0/1:54:25:29    0/1:64:29:35    0/1:39:19:19
```

</details>

<details>
<summary>Update FILTER based on QUAL</summary>

Here we update the FILTER field based on the variant QUAL field.

First, we add the filter to the header using code run in the prelude:

```bash
echo 'header.add_filter({ ID: "LowQual", Description: "Qual less than 1000" });' > examples/add_filter_to_header.js
```

Then we use that and the expression to update the FILTER where appropriate:

```bash
vcfexpress filter -p examples/add_filter_to_header.js -e "if (variant.qual < 1000) variant.FILTER = 'LowQual'; return true;" examples/trio.vcf.gz | grep -v ^## | head | cut -f 1-7
#CHROM  POS     ID      REF     ALT     QUAL    FILTER
1       876499  .       A       G       18274.6 .
1       887560  .       A       C       28966.1 .
1       887801  .       A       G       25116.2 .
1       888639  .       T       C       24827.5 .
1       888659  .       T       C       23801   .
1       897325  .       G       C       23174.8 .
1       906272  .       A       C       5300.31 .
1       908823  .       G       A       875.757 LowQual
1       909238  .       G       C       6998.41 .
```

The output header also contains:

```
##FILTER=<ID=LowQual,Description="Qual less than 1000">
```

</details>

<details>
<summary>Find variants carried by one group of samples and not the others</summary>

[`sample-groups.js`](sample-groups.js) splits `header.samples` into a group of interest and everyone else.
Edit its first line to list your samples:

```js
const samplesOfInterest = new Set(["NA12889", "NA12890"]); // this is the only line we need to change
```

It throws at load time if any of those samples are not in the VCF, and then defines:

- `sampleIndexes` / `otherSamples`: 0-based sample indexes in and out of the group
- `all_none(fn, group, values)`: `true` when `fn(values[i])` is true for every sample in `group` and false for
  every other sample. `values` is any per-sample array, such as `variant.genotypes` or `variant.format("AO")`.

Sites where both grandparents carry the alt allele but NA12877 does not:

```bash
vcfexpress filter -p examples/sample-groups.js \
    -e 'all_none(gt => gt.alts > 0, samplesOfInterest, variant.genotypes)' \
    examples/trio.vcf.gz | grep -v ^## | cut -f 1-5,10- | head -5
#CHROM  POS      ID  REF  ALT  NA12877       NA12889       NA12890
1       3407043  .   G    T    0/0:43:43:0   0/1:51:25:26  0/1:43:21:22
1       3411038  .   G    A    0/0:37:37:0   0/1:49:27:22  0/1:34:20:14
1       3421897  .   A    G    0/0:46:46:0   0/1:36:16:20  0/1:48:27:21
1       3421959  .   G    C    0/0:37:37:0   0/1:33:20:13  0/1:41:26:15
```

For checks that are not all-or-none, use the index arrays directly, e.g.
`sampleIndexes.every(i => variant.format("AO")[i][0] > 10)`.

</details>

<details>
<summary>Parse VEP / SnpEff annotations</summary>

### Parse VEP / SnpEff annotations

[`scripts/csq.js`](../scripts/csq.js) turns a VEP (`CSQ`/`vep`) or SnpEff (`ANN`/`EFF`) INFO field into one object
per transcript, with a property for each field named in the header's `Format:` description.

First, build the field index from the header in a prelude. Use `var` (not `const`) so that more than one prelude
can set it:

```js
// prelude.js, loaded after scripts/csq.js
var desc = parse_description(header.info_get("vep").Description);
// desc maps field name to position, e.g. { Allele: 0, Consequence: 1, IMPACT: 2, ... }
```

Then wrap the INFO value in a `CSQS` in the expression:

```bash
vcfexpress filter -p scripts/csq.js -p prelude.js \
    -e "new CSQS(variant.info('vep'), desc).any(c => c.IMPACT === 'HIGH')" \
    input.vcf.gz -o high-impact.bcf
```

`CSQS` methods:

```js
const csqs = new CSQS(variant.info('vep'), desc);   // empty if the variant has no annotation
csqs.any(c => c.IMPACT === 'HIGH')                  // true if any transcript matches
csqs.all(c => c.gnomADe_AF < 0.01)                  // true if every transcript matches
csqs.filter(c => c.IMPACT === 'HIGH')               // array of matching CSQ objects
csqs.map(c => c.SYMBOL)                             // array of values
for (const c of csqs) { /* ... */ }                 // iterable
String(csqs)                                        // "{Allele: G, Consequence: ..., IMPACT: HIGH, ...},\n..."
```

Field values on each `CSQ`:

- Text fields (`c.IMPACT`, `c.SYMBOL`, `c.Consequence`) are strings, `""` if empty.
- Fields listed in `NUMBER_FIELDS` (`AF`, `gnomAD*_AF`, `MAX_AF`, `DISTANCE`, ...) are numbers, or `null` if empty or
  missing. Add more in a prelude with `NUMBER_FIELDS.add("CADD_PHRED");`.
- Names not in the header are `undefined`.

Set an INFO flag instead of filtering. [`scripts/high_impact_header.js`](../scripts/high_impact_header.js) adds the
`HIGH_IMPACT` header line and sets `desc`:

```bash
vcfexpress filter -p scripts/csq.js -p scripts/high_impact_header.js \
    -s "HIGH_IMPACT=new CSQS(variant.info('vep'), desc).any(c => c.IMPACT === 'HIGH')" \
    input.vcf.gz -o annotated.bcf
```

Or print the high-impact consequences per site:

```bash
vcfexpress filter -p scripts/csq.js -p prelude.js \
    -e "new CSQS(variant.info('vep'), desc).any(c => c.IMPACT === 'HIGH')" \
    -t '${variant.chrom}:${variant.pos}\t${new CSQS(variant.info("vep"), desc).filter(c => c.IMPACT === "HIGH").map(c => c.Consequence).join(",")}' \
    input.vcf.gz
```

</details>
