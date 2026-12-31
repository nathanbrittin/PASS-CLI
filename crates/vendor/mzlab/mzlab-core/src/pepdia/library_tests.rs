//! Tables of transitions with invented peptides.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;

/// y ions of AGLTSVEK, singly charged, from the residue masses.
const Y: [(usize, f64); 5] = [
    (3, 375.223_82),
    (4, 462.255_85),
    (5, 563.303_53),
    (6, 676.387_59),
    (7, 733.409_06),
];

fn table(head: &str, row: impl Fn(usize, f64) -> String) -> String {
    let rows: Vec<String> = Y.iter().map(|(n, mz)| row(*n, *mz)).collect();
    format!("{head}\n{}\n", rows.join("\n"))
}

#[test]
fn the_names_of_four_programs_give_the_same_library() {
    let osw = table(
        "PrecursorMz\tProductMz\tTr_recalibrated\tLibraryIntensity\tdecoy\tFullUniModPeptideName\tPrecursorCharge\tUniprotID\tFragmentType\tFragmentCharge\tFragmentSeriesNumber",
        |n, mz| format!("402.7\t{mz}\t12.5\t{}\t0\tAGLTSVEK\t2\t2/INV1/INV2\ty\t1\t{n}", n * 10),
    );
    let diann = table(
        "ModifiedPeptide,PrecursorCharge,Tr_recalibrated,ProductMz,LibraryIntensity,FragmentType,FragmentCharge,FragmentSeriesNumber,FragmentLossType,ProteinGroup",
        |n, mz| format!("_AGLTSVEK_,2,12.5,{mz},{},y,1,{n},noloss,INV1;INV2", n * 10),
    );
    let spectronaut = table(
        "ModifiedPeptide\tPrecursorCharge\tiRT\tFragmentMz\tRelativeIntensity\tFragmentType\tFragmentCharge\tFragmentNumber\tUniProtIds",
        |n, mz| format!("_AGLTSVEK_\t2\t12.5\t{mz}\t{}\ty\t1\t{n}\tINV1;INV2", n * 10),
    );
    let peakview = table(
        "Q1\tQ3\tRT_detected\tmodification_sequence\tprec_z\trelative_intensity\tfrg_type\tfrg_z\tfrg_nr\tuniprot_id",
        |n, mz| format!("402.7\t{mz}\t12.5\tAGLTSVEK\t2\t{}\ty\t1\t{n}\tINV1;INV2", n * 10),
    );
    let first = Library::read(osw.as_bytes()).unwrap();
    let a = &first.assays[0];
    assert_eq!(
        (a.sequence.as_str(), a.charge, a.rt),
        ("AGLTSVEK", 2, Some(12.5))
    );
    assert_eq!(a.proteins, ["INV1", "INV2"]);
    assert_eq!(a.ions.len(), 5);
    assert_eq!((a.ions[0].number, a.ions[0].share), (7, 1.0));
    // the last residue of the decoy stays, so y1 does not tell them apart; the others do
    assert!(a.ions.iter().all(|i| (i.mz - i.decoy).abs() > 0.01));
    for other in [diann, spectronaut, peakview] {
        assert_eq!(Library::read(other.as_bytes()).unwrap(), first);
    }
}

#[test]
fn a_modification_is_read_as_each_program_writes_it() {
    for (text, want) in [
        ("_AC(UniMod:4)DEK_", "AC[UNIMOD:4]DEK"),
        ("_AC[Carbamidomethyl (C)]DEK_", "AC[Carbamidomethyl]DEK"),
        ("AC[+57]DEK", "AC[Carbamidomethyl]DEK"),
        (
            "_[Acetyl (Protein N-term)]AM(UniMod:35)K_",
            "[Acetyl]-AM[UNIMOD:35]K",
        ),
        (".(UniMod:1)AAK", "[UNIMOD:1]-AAK"),
        // what this engine writes itself
        ("[Acetyl]-AM[Oxidation]K", "[Acetyl]-AM[Oxidation]K"),
    ] {
        assert_eq!(notation(text), want);
    }
}

#[test]
fn what_cannot_be_used_is_counted() {
    let head = "ModifiedPeptide\tPrecursorCharge\tProductMz\tLibraryIntensity\tFragmentType\tFragmentSeriesNumber\tDecoy";
    let good = table(head, |n, mz| {
        format!("AGLTSVEK\t2\t{mz}\t5\ty\t{n}\t0\nAGLTSVEK\t3\t{mz}\t5\ty\t{n}\t1")
    });
    // a fragment with the m/z of another one, a peptide with too few, a name no one knows
    let odd = "AGLTSVEK\t2\t500.1\t9\ty\t2\t0\nGGLTSVEK\t2\t375.2238\t5\ty\t3\t0\nAG[Nothing]TSVEK\t2\t375.2\t5\ty\t3\t0\n";
    let l = Library::read(format!("{good}{odd}").as_bytes()).unwrap();
    assert_eq!((l.assays.len(), l.decoys), (1, 5));
    assert_eq!(l.left["fragments"], 1);
    assert_eq!(l.left["modification"], 1);
    let e = Library::read(b"ModifiedPeptide\tPrecursorCharge\n").unwrap_err();
    assert_eq!(e.key, "err.pepdia.column");
    let e = Library::read(format!("{head}\n").as_bytes()).unwrap_err();
    assert_eq!(e.key, "err.pepdia.empty");
}
