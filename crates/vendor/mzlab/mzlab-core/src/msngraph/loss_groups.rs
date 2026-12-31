//! The opt-in key `loss_groups` of an `msn-graph/1`: the text is made by `mzlab_feat::chem::loss_report::groups`, which needs the structure rules; here only
//! the place of the key (the graph without it does not change).

/// `graph` with the key `loss_groups` (its value is `value`) added after the keys that are there, and before `view`.
pub fn with_loss_groups(graph: &str, value: &str) -> String {
    super::view::with_key(graph, "loss_groups", value)
}
