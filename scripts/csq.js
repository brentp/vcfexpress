const BASE_NUMBER_FIELDS = [
    "AF", "AFR_AF", "AMR_AF", "ASN_AF", "EUR_AF", "EAS_AF", "SAS_AF", "AA_AF", "EA_AF",
    "gnomAD_AF", "gnomAD_AFR_AF", "gnomAD_AMR_AF", "gnomAD_ASJ_AF", "gnomAD_EAS_AF",
    "gnomAD_FIN_AF", "gnomAD_NFE_AF", "gnomAD_OTH_AF", "gnomAD_SAS_AF",
    "gnomAD_NFE_NWE_AF", "gnomAD_NFE_SEU_AF", "gnomAD_NFE_SWE_AF", "gnomAD_NFE_ONF_AF",
    "gnomAD_NFE_EST_AF", "gnomAD_NFE_MED_AF", "gnomAD_NFE_SCA_AF", "gnomAD_NFE_BAL_AF",
    "gnomAD_NFE_IBS_AF", "gnomAD_NFE_TSI_AF", "gnomAD_NFE_FOE_AF", "gnomAD_NFE_IB",
    "MAX_AF", "MAX_AF_POPS", "ALLELE_NUM", "DISTANCE",
];

// If a field starts with gnomAD_, also add gnomADe_... and gnomADg_...
let NUMBER_FIELDS = new Set(BASE_NUMBER_FIELDS);
for (const field of BASE_NUMBER_FIELDS) {
    if (field.startsWith("gnomAD_")) {
        NUMBER_FIELDS.add(field.replace(/^gnomAD_/, "gnomADe_"));
        NUMBER_FIELDS.add(field.replace(/^gnomAD_/, "gnomADg_"));
    }
}

// Cache a getter-based prototype per header object so CSQ instances avoid Proxy overhead.
const CSQ_PROTO_CACHE = new WeakMap();

function get_csq_proto(header) {
    let proto = CSQ_PROTO_CACHE.get(header);
    if (proto !== undefined) return proto;

    proto = Object.create(CSQ.prototype);
    for (const [name, fieldIndex] of Object.entries(header)) {
        if (name in CSQ.prototype) continue;
        Object.defineProperty(proto, name, {
            enumerable: true,
            configurable: true,
            get() {
                let value;
                if (this.parsed_fields !== null) {
                    value = this.parsed_fields[fieldIndex];
                } else if (typeof this.raw_fields === "string") {
                    value = scan_field(this, fieldIndex);
                } else {
                    value = this.raw_fields[fieldIndex];
                }
                if (NUMBER_FIELDS && NUMBER_FIELDS.has(name)) {
                    if (value === undefined || value === "") return null;
                    const num = Number(value);
                    return Number.isNaN(num) ? null : num;
                }
                return value;
            },
        });
    }
    CSQ_PROTO_CACHE.set(header, proto);
    return proto;
}

// Return field `idx` of csq.raw_fields without splitting the whole entry (which would
// allocate a string per field). The start offset of the last field found is remembered
// in csq.cur_idx/cur_pos, so reading fields in increasing order scans the string once;
// reading an earlier field restarts from the beginning.
function scan_field(csq, idx) {
    const s = csq.raw_fields;
    let k = 0;
    let start = 0;
    if (idx >= csq.cur_idx) {
        k = csq.cur_idx;
        start = csq.cur_pos;
    }
    for (; k < idx; k++) {
        start = s.indexOf("|", start) + 1;
        if (start === 0) return undefined;
    }
    csq.cur_idx = idx;
    csq.cur_pos = start;
    const end = s.indexOf("|", start);
    return end === -1 ? s.slice(start) : s.slice(start, end);
}

function create_csq(fields, header, proto) {
    const obj = Object.create(proto);
    obj.raw_fields = fields;
    obj.header = header;
    obj.parsed_fields = null;
    obj.cur_idx = 0;
    obj.cur_pos = 0;
    return obj;
}

class CSQ {
    constructor(fields, header) {
        // header is a dictionary mapping field names to 0-based indices,
        // e.g. { Allele: 0, Consequence: 1, IMPACT: 2, cDNA_position: 3, AF: 4 }
        return create_csq(fields, header, get_csq_proto(header));
    }

    static new(fields, header) {
        return new CSQ(fields, header);
    }

    parse_fields() {
        if (this.parsed_fields === null) {
            this.parsed_fields =
                typeof this.raw_fields === "string"
                    ? this.raw_fields.split("|")
                    : this.raw_fields;
        }
    }

    toString() {
        const parts = [];
        for (const name of Object.keys(this.header)) {
            const value = this[name];
            parts.push(`${name}: ${value === null || value === undefined || value === "" ? "null" : value}`);
        }
        return `{${parts.join(", ")}}`;
    }
}

class CSQS {
    constructor(csq, header) {
        if (csq == null) {
            this.csqs = [];
            return;
        }
        const entries = typeof csq === "string" ? csq.split(",") : csq;
        const proto = get_csq_proto(header);
        const out = new Array(entries.length);
        for (let i = 0; i < entries.length; i++) {
            out[i] = create_csq(entries[i], header, proto);
        }
        this.csqs = out;
    }

    static new(csq, header) {
        return new CSQS(csq, header);
    }

    any(fn) {
        return this.csqs.some(fn);
    }

    all(fn) {
        return this.csqs.every(fn);
    }

    filter(fn) {
        return this.csqs.filter(fn);
    }

    map(fn) {
        return this.csqs.map(fn);
    }

    [Symbol.iterator]() {
        return this.csqs[Symbol.iterator]();
    }

    toString() {
        return this.csqs.map((c) => c.toString()).join(",\n");
    }
}

function parse_description(description) {
    // Remove quotes and whitespace
    const cleaned = description.replace(/"/g, "").replace(/\s+/g, "");

    // Determine the correct split point
    let match = cleaned.match(/Format:(.+)/);
    if (!match) {
        match = cleaned.match(/:'(.+)/);
    }
    if (!match) {
        return null;
    }

    const formatStr = match[1];
    const header = {};
    let idx = 0;
    for (let value of formatStr.split("|")) {
        if (value.length === 0) continue;
        // Remove any trailing/enclosing characters like ')', '>', "'", ']', '['
        value = value.replace(/[)>'\[\]]/g, "");
        // Strip leading 'Effect(' if present (e.g. SnpEff EFF header)
        value = value.replace(/^'?Effect\(/, "");
        if (value.length > 0) {
            header[value] = idx;
        }
        idx++;
    }
    return header;
}
