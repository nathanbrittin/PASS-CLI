//! Native decoder admission. Each open RAW reader owns its error and instrument logs.
use opentfraw::error_log::ErrorEntry;
use opentfraw::generic_data::{GenericDataHeader, GenericRecord, GenericValue};
use opentfraw::RawFileReader;

fn header_bytes(header: &GenericDataHeader) -> usize {
    let fields = &header.fields;
    fields.iter().fold(size_of_val(fields.as_slice()), |n, f| {
        n.saturating_add(f.label.capacity())
    })
}

fn log_bytes(errors: &[ErrorEntry], records: &[GenericRecord]) -> usize {
    let errors = errors.iter().fold(size_of_val(errors), |n, e| {
        n.saturating_add(e.message.capacity())
    });
    // GenericRecord::read allocates fresh Arc labels per record. The record
    // array is briefly held as both a Vec and an Arc during open.
    let mut n = errors.saturating_add(size_of_val(records).saturating_mul(2));
    for record in records {
        n = n.saturating_add(size_of_val(record.values.as_slice()));
        for (label, value) in &record.values {
            n = n
                .saturating_add(2 * size_of::<usize>())
                .saturating_add(label.len());
            if let GenericValue::String(text) = value {
                n = n.saturating_add(text.capacity());
            }
        }
    }
    n
}

pub(super) fn reader_bytes(raw: &RawFileReader) -> usize {
    let mut n = raw
        .scan_parameters
        .cache_bytes()
        .saturating_add(log_bytes(&raw.error_log, &raw.inst_log))
        .saturating_add(header_bytes(&raw.inst_log_header));
    // The status records either share inst_log or remain encoded during indexing.
    if let Some(status) = &raw.status_log {
        n = n
            .saturating_add(status.encoded_bytes())
            .saturating_add(header_bytes(&status.header));
    }
    n
}

#[test]
fn logs_charge_empty_entries_and_nested_strings() {
    let mut errors = [ErrorEntry {
        time: 0.,
        message: String::new(),
    }];
    assert_eq!(log_bytes(&errors, &[]), size_of_val(&errors));
    errors[0].message = String::with_capacity(1024);
    let mut record = GenericRecord::default();
    record.values.push((
        "field".into(),
        GenericValue::String(String::with_capacity(2048)),
    ));
    let payload = size_of_val(&errors) + 1024 + size_of_val(record.values.as_slice()) + 5 + 2048;
    assert!(log_bytes(&errors, &[record]) >= payload + size_of::<GenericRecord>());
}
