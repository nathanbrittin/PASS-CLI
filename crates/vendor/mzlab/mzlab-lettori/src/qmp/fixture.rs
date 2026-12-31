const MAGIC: &[u8] = b"\x00\x01\x00\x00Standard Jet DB\x00\x01\x00\x00\x00";

pub fn record(id: u32, unit: u16, mass: Option<f64>, ticks: i64, value: f64) -> Vec<u8> {
    let mut data = vec![0; 80];
    data[0] = 29;
    data[6..10].copy_from_slice(&id.to_le_bytes());
    data[44] = u8::from(mass.is_some());
    data[56] = 1;
    data[62..64].copy_from_slice(&unit.to_le_bytes());
    data[66] = 11;
    data[68] = 1;
    data[78] = 3;
    let mut offsets = vec![80u16; 8];
    for field in [
        mass.map(f64::to_le_bytes),
        Some(value.to_le_bytes()),
        Some(ticks.to_le_bytes()),
    ] {
        if let Some(bytes) = field {
            data.extend(0x80000008u32.to_le_bytes());
            data.extend([0; 8]);
            data.extend(bytes);
        }
        offsets.push(data.len() as u16);
    }
    data.extend(offsets.into_iter().rev().flat_map(u16::to_le_bytes));
    data.extend([10, 0, 255, 255, 255, 255]);
    data
}

pub fn database(rows: &[Vec<u8>]) -> Vec<u8> {
    let mut file = vec![0; 3 * 4096];
    file[..MAGIC.len()].copy_from_slice(MAGIC);
    let table = &mut file[4096..8192];
    table[0] = 2;
    table[16] = rows.len() as u8;
    table[45] = 29;
    let mut pos = 63 + 25 * 29;
    for i in 0..29 {
        let name = match i {
            0 => "MeasureDataHistoryID",
            1 => "DeviceComponentDataID",
            26 => "MeasureDataHistoryZDataBlob",
            27 => "MeasureDataHistoryYDataBlob",
            28 => "MeasureDataHistoryXDataBlob",
            _ => "Other",
        };
        table[pos] = (2 * name.len()) as u8;
        pos += 2;
        for byte in name.bytes() {
            table[pos] = byte;
            pos += 2;
        }
    }
    let page = &mut file[8192..];
    page[0] = 1;
    page[4] = 1;
    page[12] = rows.len() as u8;
    let mut end = 4096;
    for (i, r) in rows.iter().enumerate() {
        let start = end - r.len();
        page[start..end].copy_from_slice(r);
        page[14 + 2 * i..16 + 2 * i].copy_from_slice(&(start as u16).to_le_bytes());
        end = start;
    }
    file
}
