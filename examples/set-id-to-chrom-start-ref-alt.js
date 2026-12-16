function set_id(variant) {
    const alt = variant.ALT[0];
    variant.id = `${variant.chrom}-${variant.pos}-${variant.REF}-${alt}`;
    return true;
}
