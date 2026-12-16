header.add_info({ ID: "af_copy", Number: "1", Description: "adding a single field", Type: "Float" });

var header_desc = header.info_get("vep").Description;
var desc = parse_description(header_desc);
