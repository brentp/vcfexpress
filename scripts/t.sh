# load the csq code (csq.js), then add the af_copy field and define `desc` from the header (pre.js)
./target/debug/vcfexpress filter -e "new CSQS(variant.info('vep'), desc).any(c => c.IMPACT === 'HIGH')" \
        -o var.bcf gnomad.genomes.v4.0.sites.chrY.vcf.bgz \
        -p scripts/csq.js \
        -p scripts/pre.js \
        -s 'af_copy=variant.info("AF", 0)'

time ./target/release/vcfexpress filter -e "new CSQS(variant.info('vep'), desc).any(c => c.IMPACT === 'HIGH')" \
    -s "HIGH_IMPACT=new CSQS(variant.info('vep'), desc).any(c => c.IMPACT === 'HIGH')" \
    -p scripts/csq.js \
    -p scripts/high_impact_header.js \
    -o hi.bcf gnomad.genomes.v4.0.sites.chrY.vcf.bgz
