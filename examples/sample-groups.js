const samplesOfInterest = new Set(["GB115_Laurel-16", "GB115_Laurel-14"]); // this is the only line we need to change

const samples = header.samples;
const sampleIndexes = [];
const otherSamples = [];
for (let i = 0; i < samples.length; i++) {
    if (samplesOfInterest.has(samples[i])) {
        sampleIndexes.push(i);
    } else {
        otherSamples.push(i);
    }
}

if (sampleIndexes.length !== samplesOfInterest.size) {
    throw new Error("didn't find all samples of interest in vcf");
}

// Returns true iff `fn(values[i])` is true for every sample in `group`
// and false for every other sample.
function all_none(fn, group, values) {
    if (values.length !== samples.length) {
        throw new Error("values must have the same length as header.samples");
    }
    const groupSet = group instanceof Set ? group : new Set(group);
    for (let i = 0; i < values.length; i++) {
        const b = Boolean(fn(values[i]));
        if (b !== groupSet.has(samples[i])) {
            return false;
        }
    }
    return true;
}
