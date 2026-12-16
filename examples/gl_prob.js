// Get the posterior genotype probability from log10 genotype likelihoods (GL).
function genotype_prob(GL, alts) {
    if (!GL || alts < 0 || GL.length < 3 || alts >= GL.length) {
        return 0.0;
    }

    const target = GL[alts];
    if (!Number.isFinite(target)) {
        return 0.0;
    }

    // Compute sum of all likelihoods
    let sum_L = 0;
    for (let i = 0; i < GL.length; i++) {
        const gl = GL[i];
        if (!Number.isFinite(gl)) {
            return 0.0;
        }
        sum_L += 10 ** gl;
    }

    if (sum_L === 0 || !Number.isFinite(sum_L)) {
        return 0.0;
    }

    // Compute probability for the requested index (0-based)
    return (10 ** target) / sum_L;
}

function GT_prob(sample) {
    const gt = sample.GT;
    if (!gt || gt.length === 0) {
        return 0.0;
    }
    for (let i = 0; i < gt.length; i++) {
        if (gt[i] === null) {
            return 0.0;
        }
    }
    return genotype_prob(sample.GL, sample.alts);
}

/*
const GL = [-6.3, -2.1, 0];

print("Probability for index 0:", genotype_prob(GL, 0)); // 0.0000004972
print("Probability for index 1:", genotype_prob(GL, 1)); // 0.0078806799
print("Probability for index 2:", genotype_prob(GL, 2)); // 0.9921188228
print("Probability for index -1:", genotype_prob(GL, -1)); // 0.0
*/
