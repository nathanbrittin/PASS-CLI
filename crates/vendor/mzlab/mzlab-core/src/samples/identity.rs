//! Resolve a batch before applying any changes. A position is never an acquisition ID.
use super::{json::bad, Sample};
use crate::{error::Result, runname::base};

fn matches(key: &Sample, row: &Sample) -> bool {
    if !key.sha256.is_empty() && !key.sha256.eq_ignore_ascii_case(&row.sha256) {
        return false;
    }
    if !key.injection_id.is_empty() && key.injection_id != row.injection_id {
        return false;
    }
    if key.sha256.is_empty()
        && key.injection_id.is_empty()
        && (base(&key.file).is_empty() || base(&key.file) != base(&row.file))
    {
        return false;
    }
    (key.sub.is_empty() || key.sub == row.sub)
        && (key.channel_id.is_empty() || key.channel_id == row.channel_id)
        && (key.polarity.is_none() || key.polarity == row.polarity)
        && (key.experiment_id.is_empty() || key.experiment_id == row.experiment_id)
        && (key.phase_id.is_empty() || key.phase_id == row.phase_id)
}

/// Return one distinct target per requested acquisition, in request order.
/// Resolve against the entire table, even for the last request: an earlier
/// selection must never make an ambiguous key look unique.
pub fn resolve_samples(keys: &[Sample], targets: &[Sample]) -> Result<Vec<usize>> {
    let mut taken = vec![false; targets.len()];
    let mut result = Vec::with_capacity(keys.len());
    for key in keys {
        let mut hits = targets
            .iter()
            .enumerate()
            .filter(|(_, row)| matches(key, row));
        let error = || bad().with("file", &key.file);
        let (i, _) = hits.next().ok_or_else(error)?;
        if hits.next().is_some() || taken[i] {
            return Err(error());
        }
        taken[i] = true;
        result.push(i);
    }
    Ok(result)
}

/// The browser and native routes take two samples/1 documents in display
/// order. Return zero-based target indices in key order, never injection order.
pub(super) fn route(input: &str) -> Result<String> {
    let v = crate::json::parse(input.as_bytes())?;
    let read = |name: &str| {
        let doc = v.get(name).ok_or_else(bad)?;
        if !matches!(doc.get("samples"), Some(crate::json::Value::Arr(_))) {
            return Err(bad());
        }
        super::from_value(doc)
    };
    let indices = resolve_samples(&read("keys")?, &read("targets")?)?;
    Ok(format!(
        "[{}]",
        indices
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",")
    ))
}

#[cfg(test)]
#[path = "identity_tests.rs"]
mod tests;
