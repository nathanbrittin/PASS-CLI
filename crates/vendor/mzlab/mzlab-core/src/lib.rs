//! mzLab core: pure Rust, readable from `Read` or `&[u8]`, no native dependencies in the WASM graph.

#![forbid(unsafe_code)]
// the unit tests compare against the standard sorts
#![cfg_attr(test, allow(clippy::disallowed_methods))]
#[cfg(feature = "agilent-d")]
pub mod agilent;
#[cfg(not(feature = "agilent-d"))]
#[path = "agilent/method_only.rs"]
pub mod agilent;
pub mod csv_safe;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod analog;
pub mod pairing;
pub mod bench_stats;
pub mod budget;
pub mod budget_auto;
pub mod calib;
pub mod cite;
pub mod centroids;
pub mod adduct_table;
pub mod analysis;
pub mod axisroutes;
pub mod comprep;
pub mod comproute;
pub mod composition;
pub mod compound_name;
pub mod csv_out;
pub mod ddafinestra;
pub mod difference;
pub mod diffroute;
pub mod elements;
pub mod formula_any;
pub mod functions;
pub mod nominal;
pub mod pepdia;
pub mod pepsearch;
pub mod peptide;
pub mod peptide_panel;
pub mod proteins;
pub mod target_traces;
pub mod periodic;
pub mod powint;
pub mod entropy;
pub mod score_terms;
pub mod figure_scene;
pub mod figure_svg;
pub mod figure_tiff;
pub mod ei;
pub mod fileroutes;
pub mod hrpeaks;
pub mod hrstep;
pub mod hrroutes;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod chromeleon;
pub mod chrom_background;
pub mod trace_fondo;
pub mod trace_fondo_arpls;
pub mod trace_fondo_poly;
pub mod trace_fondo_spec;
#[cfg(test)]
mod chrom_background_test;
#[cfg(all(test, feature = "statcmp"))]
mod statcmp_test;
#[cfg(all(test, feature = "statcmp"))]
mod statcmp_detected_test;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod ccs;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
mod mobility_axis;
#[cfg(feature = "mobility")]
#[warn(clippy::unwrap_used, clippy::indexing_slicing)]
pub mod mobility_frames;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod mobility_map;
pub mod ticbg;
mod ticbg_base;
pub mod ticbg_route;
pub mod ticbg_synth;
#[cfg(test)]
mod ticbg_test;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod hashio;
pub mod hrscanbin;
pub mod nominalbin;
pub mod hrscans;
mod tic_ion;
pub mod error;
pub mod provenance;
pub mod gradient;
pub mod gunzip;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod idxcache;
pub mod idx_newer;
pub mod blocks;
mod idxcheck;
mod idxshared;
mod idxtables;
pub mod idxread;
mod idxrows;
mod idxsample;
pub mod idxcycle;
mod idxscan;
mod readat;
pub mod idxsearch;
pub mod idxsource;
pub mod idxwalk;
pub mod ion_image;
pub mod ionpattern;
pub mod isofine;
pub mod isolated_ion;
pub mod isogroup;
pub mod isofit;
pub mod isofit_batch;
pub mod isofit_csv;
pub mod isofit_json;
pub mod isofit_peaks;
pub mod isofit_svg;
pub mod isofit_table;
pub mod isofit_xlsx;
pub mod isoscore;
pub mod isosim;
#[cfg(feature = "isotopi-tutti")]
pub mod isotable;
pub mod nuclides;
pub mod itemroutes;
#[cfg(feature = "mappa-dad")]
pub mod pdapeaks;
#[cfg(feature = "dad-analisi")]
pub mod uvfeat;
pub mod acquisition;
pub mod infusion;
pub mod iteminfo;
pub mod chromlist;
pub mod layout;
mod cespread;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod json;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod json_members;
pub mod labmethods;
pub mod kinetics;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod jsonb;
pub mod lock_mass;
pub mod lockmass;
pub mod lr;
mod mapaxis;
pub mod mapcells;
pub mod mapgrid;
pub mod mapscan;
pub mod mapscan_read;
mod mapsteps;
pub mod mapzoom;
pub mod mapcascade;
pub mod maproute;
pub mod maptiles;
mod maptop;
pub mod ms2sim;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod ole;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod wiff;
pub mod origin;
pub mod originroute;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod mzidx;
pub mod mzidx_par;
pub mod mzidx_reader;
pub mod early_scan;
mod mzidx_order;
pub mod mzidx_spill;
pub mod coalesce;
pub mod msntree_build;
pub mod msngraph;
pub mod msnroute;
pub mod msntree;
pub mod filemethod;
pub mod flexname;
pub mod runname;
pub mod runfolder;
pub mod methodcheck;
pub mod methodinfo;
pub mod namemz;
pub mod methodjson;
pub mod methodview;
pub mod readers;
pub mod transport;
pub mod readers_centroids;
pub mod readers_heavy;
pub mod readers_finite;
pub mod readers_mzml;
pub mod dad_delay;
pub mod spectrum_type;
pub mod readers_session;
pub mod conv;
pub mod method;
pub mod method_fit;
pub mod version_guess;
pub mod method_fields;
pub mod method_mzml;
pub mod method_origin;
#[cfg(feature = "thermo")]
pub mod method_raw;
pub mod method_wiff;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod mzml;
pub mod mzml_estimate;
pub mod readat_stream;
mod mzmlarray;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod mzmlhead;
pub mod mzmlsrm;
pub mod manint;
pub mod manint_rtref;
#[cfg(feature = "mappa-dad")]
mod mzml_dad;
pub mod numarray;
pub mod numfmt;
pub mod numpress;
pub mod activations;
pub mod actor;
pub mod mzmlwrite;
#[cfg(any(not(target_family = "wasm"), feature = "valida"))]
pub mod mzml_validate;
pub mod pace;
pub mod parentms2;
pub mod parentms2_set;
pub mod peak1d;
pub mod baseline;
pub mod blank_ratio;
pub mod intwin;
pub mod valley;
pub mod samevalley;
pub mod peakq;
pub mod peakq_auto;
pub mod peakq_auto_click;
pub mod peakq_click;
pub mod peakq_lr;
pub mod area_unit;
pub mod peakq_lrauto;
pub mod value_word;
pub mod ion_judge;
pub mod ionstat;
pub mod ionstat_ions;
pub mod rawinfo;
pub mod rawxic;
pub mod readerxic;
#[cfg(not(target_arch = "wasm32"))]
pub mod readerxic_par;
pub mod rawprofile;
pub mod rawprofile_fig;
pub mod shape_gates;
/// The points of a stored profile that are signal or beside it.
pub mod signal_runs;
mod rawxic_judge;
pub mod rawxic_trace;
pub mod rawxic_mdf;
pub mod ionfill;
pub mod ionscale;
pub mod quant_ions;
pub mod ionfacts;
mod specsum;
mod specpeak;
#[cfg(test)]
mod specpeak_hr_tests;
#[cfg(test)]
mod specpeak_noise_tests;
#[cfg(test)]
mod specpeak_tests;
#[cfg(test)]
mod specsum_tests;
mod rawxic_json;
pub mod rawscan;
mod rawscan_json;
pub mod rawms2;
pub mod rawms2_find;
mod rawms2_spec;
mod rawms2_where;
pub mod rawms2_checks;
pub mod rawloss;
pub mod rawiso;
pub mod massdiff;
pub mod rawcomp;
pub mod rawcomp_found;
pub mod rawcomp_json;
pub mod spillrule;
mod rawiso_fig;
mod rawiso_fig_draw;
mod rawiso_found;
mod rawiso_json;
#[cfg(test)]
mod peakq_reach_test;
#[cfg(test)]
mod peakq_auto_test;
pub use mzlab_picchi::peaks;
pub mod peakext;
pub mod peak_labels;
pub use mzlab_picchi::signal;
pub use mzlab_picchi::sortc;
pub mod spare;
pub mod specwrite;
pub mod profspec;
pub mod project;
pub mod pysum;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
// raw.rs belongs to the formats work: its one std sort stays until that lands (then sortc::slice_ord)
#[allow(clippy::disallowed_methods)]
#[cfg(feature = "thermo")]
pub mod raw;
#[cfg(feature = "thermo")]
pub mod rawfilter;
#[cfg(feature = "thermo")]
pub mod methreader;
#[cfg(feature = "thermo")]
pub mod rawreader;
#[cfg(feature = "thermo")]
mod rawreader_reactions;
pub mod pressure_unit;
pub mod rng;
pub mod sequence;
pub mod viewlayout;
pub mod rois;
pub mod roles;
pub mod reflist;
pub mod search;
pub mod cmdfuzzy;
pub mod search_box;
pub mod textread;
pub mod jsonround;
pub mod smallint;
pub mod channels;
pub mod channels_uv;
pub mod routes;
pub mod routes_open;
pub mod routes_held;
pub mod mzcal;
mod mzcal_polar;
mod mzcal_routes;
pub mod rtref;
pub mod routes_sweep;
pub mod routes_xicbin;
pub mod scaninfo;
pub mod scanname;
pub mod polturn;
pub mod scanturn;
pub mod scanstats;
pub(crate) mod scanrow;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod scanparams;
pub mod mrmroutes;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod sniff;
pub mod source;
pub mod srm;
pub mod estimate;
pub mod estimates;
pub mod estimates_blank;
pub mod flow;
pub mod bp4nta;
pub mod mzrun;
pub mod step;
pub mod scantable;
pub mod spechead;
pub mod scanpick;
pub mod specdeconv;
pub mod specres;
pub mod specdiff;
pub mod specpeaks;
mod scan_window;
mod linejoin;
pub mod spectrum;
pub mod subxic;
pub mod upload;
pub mod window;
pub mod xlsx;
pub mod zip;
pub mod zipstream;
pub mod zipread;
pub mod publink;
pub mod pack;
pub mod pack_read;
#[cfg(test)]
mod pack_tests;
#[warn(clippy::unwrap_used, clippy::indexing_slicing, clippy::cast_possible_truncation)]
pub mod xmltree;
pub mod similarity;
pub mod ratio;
pub mod pca;
pub mod flowpreview;
pub mod flowpreview_plan;
pub mod qaqc;
#[cfg(feature = "ms2annot")]
pub mod glycan;
pub mod glob;
pub mod statistics;
pub mod statmat;
#[cfg(feature = "statcmp")]
pub mod statcmp;
#[cfg(feature = "statcmp")]
mod statcmp_plan;
pub mod statref;
pub mod statroute;
pub mod kendrick;
pub mod stats;
pub mod tracestat;
pub mod subformulas;
pub mod samples;
pub mod series_union;
pub mod molecules;
pub mod design;

pub use error::{Error, Result};

/// Version of the core crate.
pub fn version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn version_is_set() {
        assert!(!version().is_empty());
    }
}