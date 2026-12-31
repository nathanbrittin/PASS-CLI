//! The status log of the other controllers (pump, column oven, sampler): records of named values over time, in the layout of the log of the mass
//! spectrometer. Flow, composition, pressure and oven temperature of the run are here even when no channel of the file has them.
use std::io::{Read, Seek};

use super::*;
use crate::error_log::{read_log, ErrorEntry};
use crate::status_log::{read_before, StatusLog};

/// The status log of one controller that is not the mass spectrometer.
#[derive(Debug)]
pub struct DeviceLog {
    /// Position of the controller in the list of the file.
    pub controller: usize,
    pub log: StatusLog,
}

/// What the controllers that are not the mass spectrometer recorded.
#[derive(Debug, Default)]
pub struct DeviceLogs {
    /// The status logs with at least two records. A log whose records have a counter in place of the time (the audit trail) is not one of them.
    pub status: Vec<DeviceLog>,
    /// The messages of each controller that has some, with its position in the list of the file.
    pub errors: Vec<(usize, Vec<ErrorEntry>)>,
    /// The status logs and the messages that cannot be read.
    pub unread: usize,
}

impl RawFileReader {
    pub fn device_logs<R: Read + Seek>(&self, source: &mut R) -> DeviceLogs {
        let mut r = self.bounded(source);
        let mut out = DeviceLogs::default();
        let addrs = &self.raw_file_info.preamble.run_header_addrs;
        for (controller, &addr) in addrs.iter().enumerate() {
            if addr == 0 || self.unread_header(addr) {
                continue;
            }
            let Ok(rh) = r.seek_to(addr).and_then(|()| RunHeader::read(&mut r, self.version)) else {
                continue;
            };
            if self.is_ms_run(&rh) {
                continue;
            }
            let info = &rh.sample_info;
            if info.inst_log_length > 1 {
                let region = rh.error_log_addr.saturating_sub(rh.inst_log_addr);
                match read_before(&mut r, rh.inst_log_addr, info.inst_log_length, region) {
                    Ok(Some(log)) if counter(log.times_min()) => {}
                    Ok(Some(log)) => out.status.push(DeviceLog { controller, log }),
                    _ => out.unread += 1,
                }
            }
            match read_log(&mut r, self.version, rh.error_log_addr, info.error_log_length) {
                Ok(log) if log.is_empty() => {}
                Ok(log) => out.errors.push((controller, log)),
                Err(_) => out.unread += 1,
            }
        }
        out
    }
}

/// Whether the times are 0, 1, 2...: the number of the record, not a time.
fn counter(t: &[f32]) -> bool {
    t.iter().enumerate().all(|(k, t)| *t == k as f32)
}
