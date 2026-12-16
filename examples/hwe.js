function erfc(x) {
    // Coefficients for the approximation
    const a1 = 0.254829592;
    const a2 = -0.284496736;
    const a3 = 1.421413741;
    const a4 = -1.453152027;
    const a5 = 1.061405429;
    const p = 0.3275911;

    // Sign of x
    const sign = x < 0 ? -1 : 1;
    x = Math.abs(x);

    // Compute the approximation
    const t = 1 / (1 + p * x);
    const exp_term = Math.exp(-x * x);
    const poly = (((((a5 * t + a4) * t) + a3) * t + a2) * t + a1) * t;

    const erf_approx = 1 - poly * exp_term;
    return 1 - sign * erf_approx; // Compute erfc(x) = 1 - erf(x)
}

function chi_square_p_value(chi2) {
    // Compute p-value from chi-square statistic with 1 degree of freedom
    return erfc(Math.sqrt(chi2 / 2)) / 2;
}

function hwe(variant) {
    // Bail if more than 1 alt allele
    if (variant.ALT.length > 1) return null;

    return hwe_alts(variant.genotypes);
}

function has_missing_allele(gt) {
    if (gt.length === undefined) return false;
    if (gt.length === 0) return true;
    for (let j = 0; j < gt.length; j++) {
        if (gt[j].allele === null) return true;
    }
    return false;
}

function hwe_alts(gts) {
    // Count genotype classes, skipping missing genotypes (e.g. ./.)
    let obs_hom_ref = 0;
    let obs_het = 0;
    let obs_hom_alt = 0;
    for (let i = 0; i < gts.length; i++) {
        const gt = gts[i];
        if (has_missing_allele(gt)) continue;
        const alts = gt.alts;
        if (alts === 0) obs_hom_ref++;
        else if (alts === 1) obs_het++;
        else if (alts === 2) obs_hom_alt++;
    }

    const n = obs_hom_ref + obs_het + obs_hom_alt;
    if (n === 0) return null;

    // Calculate allele frequencies
    const aaf = (obs_het + 2 * obs_hom_alt) / (2 * n);
    const raf = 1.0 - aaf;

    // Expected counts under HWE
    const exp_hom_ref = (raf * raf) * n;
    const exp_het = 2 * raf * aaf * n;
    const exp_hom_alt = (aaf * aaf) * n;

    // Calculate chi-square components
    let x2 = 0;
    if (exp_hom_ref > 0) x2 += ((obs_hom_ref - exp_hom_ref) ** 2) / exp_hom_ref;
    if (exp_het > 0) x2 += ((obs_het - exp_het) ** 2) / exp_het;
    if (exp_hom_alt > 0) x2 += ((obs_hom_alt - exp_hom_alt) ** 2) / exp_hom_alt;

    // Calculate p-value
    return chi_square_p_value(x2);
}

function test_hwe_alts() {
    // Test case 1: Perfect HWE
    const gts1 = [
        { alts: 0 }, { alts: 0 }, { alts: 0 }, { alts: 0 }, // 4 ref/ref
        { alts: 1 }, { alts: 1 }, { alts: 1 }, { alts: 1 }, // 4 ref/alt
        { alts: 2 }, { alts: 2 },                           // 2 alt/alt
    ];
    const p1 = hwe_alts(gts1);
    if (!(p1 > 0.05)) {
        throw new Error(`Expected HWE p-value > 0.05 for balanced case, got ${p1}`);
    }

    // Test case 2: Strong deviation from HWE
    const gts2 = [
        { alts: 0 }, { alts: 0 }, // 2 ref/ref
        { alts: 2 }, { alts: 2 }, // 2 alt/alt
        { alts: 2 }, { alts: 2 }, // No heterozygotes
    ];
    const p2 = hwe_alts(gts2);
    if (!(p2 < 0.05)) {
        throw new Error(`Expected HWE p-value < 0.05 for unbalanced case, got ${p2}`);
    }

    // Test case 3: Empty input
    const p3 = hwe_alts([]);
    if (p3 !== null) {
        throw new Error(`Expected null for empty genotypes, got ${p3}`);
    }
}
