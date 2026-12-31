//! The tune data of an MS run: a second schema right after the one of the trailer, then one record per tune file of the run, up to the scan index.
//! The block closes exactly there in every version read (50, 60, 62, 64 and 66), so a block that does not is not one.

use super::{BinaryReader, RawFileReader};
use crate::generic_data::{GenericDataHeader, GenericRecord};
use std::io::{Cursor, Read, Seek};

/// The largest block read: the longest known, of a Tribrid, has 6,260 fields in half a megabyte.
const MAX_BYTES: u64 = 4 * 1024 * 1024;
const MAX_FIELDS: u32 = 20_000;

impl RawFileReader {
    /// The records of the tune data in file order, with the gaps that carry the titles of its sections; empty when the file has none.
    pub fn tune_data<R: Read + Seek>(&self, source: &mut R) -> Vec<GenericRecord> {
        let len = self.run_header.scan_index_addr.saturating_sub(self.schemas_addr);
        if self.schemas_addr == 0 || len > MAX_BYTES {
            return Vec::new();
        }
        let mut r = self.bounded(source);
        let block = r.seek_to(self.schemas_addr).and_then(|()| r.read_bytes(len as usize));
        // without a trailer, or after one of a single field (GC triple quadrupoles), the schema found is already the one of the tune data
        let skip_trailer = self.scan_parameters_header.fields.len() > 1;
        block.map_or_else(|_| Vec::new(), |b| records(&b, skip_trailer))
    }
}

fn records(block: &[u8], skip_trailer: bool) -> Vec<GenericRecord> {
    let mut r = BinaryReader::new(Cursor::new(block));
    if skip_trailer && !matches!(GenericDataHeader::try_read(&mut r), Ok(Some(_))) {
        return Vec::new();
    }
    let Ok(Some(schema)) = GenericDataHeader::try_read_up_to(&mut r, MAX_FIELDS) else {
        return Vec::new();
    };
    let left = block.len() - r.position() as usize;
    if left == 0 || !left.is_multiple_of(schema.fixed_record_size()) {
        return Vec::new();
    }
    let n = left / schema.fixed_record_size();
    (0..n)
        .map_while(|_| GenericRecord::read(&mut r, &schema).ok())
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_util::pascal_string;

    const GAP: u32 = 0;
    const F32: u32 = 10;

    fn schema(fields: &[(u32, &str)]) -> Vec<u8> {
        let mut b = (fields.len() as u32).to_le_bytes().to_vec();
        for (t, label) in fields {
            b.extend(t.to_le_bytes());
            b.extend(0u32.to_le_bytes());
            b.extend(pascal_string(label));
        }
        b
    }

    fn block(records: &[f32]) -> Vec<u8> {
        let mut b = schema(&[(F32, "Ion Injection Time (ms):"), (F32, "Scan Event:")]);
        b.extend(schema(&[(GAP, "POSITIVE POLARITY"), (F32, "Tube Lens (V):")]));
        b.extend(records.iter().flat_map(|v| v.to_le_bytes()));
        b
    }

    fn values(b: &[u8], skip: bool) -> Vec<Option<f64>> {
        records(b, skip).iter().map(|r| r.get_f64("Tube Lens (V):")).collect()
    }

    #[test]
    fn one_record_per_tune_file_up_to_the_scan_index() {
        assert_eq!(values(&block(&[40.0]), true), [Some(40.0)]);
        assert_eq!(values(&block(&[40.0, 55.0]), true), [Some(40.0), Some(55.0)]);
    }

    #[test]
    fn the_first_schema_is_the_tune_one_without_a_trailer() {
        let mut b = schema(&[(GAP, "Tune"), (F32, "Tube Lens (V):"), (F32, "Skimmer (V):")]);
        b.extend([12.0f32, 3.0].iter().flat_map(|v| v.to_le_bytes()));
        assert_eq!(values(&b, false), [Some(12.0)]);
        assert!(records(&b, true).is_empty());
    }

    #[test]
    fn a_block_that_does_not_close_on_the_scan_index_is_not_read() {
        let mut b = block(&[40.0]);
        b.pop();
        assert!(records(&b, true).is_empty());
        assert!(records(&block(&[]), true).is_empty());
        assert!(records(&[], true).is_empty());
    }
}
