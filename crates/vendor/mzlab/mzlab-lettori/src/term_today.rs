//! The PSI-MS terms of a header whose name changed: a file may carry the older one, which the check of a conversion refuses. A text, one term per line, for
//! the reason given in `open/mzml_terms.rs`.

/// Header terms (analyzers, instrument models, programs) that older files name in another way, with the name of today.
const RENAMED: &str = "\
1000076-negative polarity acquisition
1000077-positive polarity acquisition
1000079-fourier transform ion cyclotron resonance
1000121-SCIEX instrument model
1000138-normalized collision energy
1000139-4000 QTRAP
1000141-apex IV
1000142-apex Q
1000148-autoflex II
1000149-autoflex TOF/TOF
1000151-BioTOF II
1000152-BioTOF-Q
1000156-esquire 4000
1000157-esquire 6000
1000161-HCTplus
1000177-microflex
1000178-microTOF LC
1000189-Q-Tof Ultima
1000192-Quattro Ultima
1000201-ultraflex
1000202-ultraflex TOF/TOF
1000325-constant neutral gain spectrum
1000326-constant neutral loss spectrum
1000469-6120A Quadrupole LC/MS
1000500-scan window upper limit
1000501-scan window lower limit
1000526-Waters raw format
1000527-highest observed m/z
1000528-lowest observed m/z
1000534-MassLynx
1000536-Data Explorer
1000538-massWolf
1000562-ABI WIFF format
1000563-Thermo RAW format
1000564-PSI mzData format
1000565-Micromass PKL format
1000566-ISB mzXML format
1000567-Bruker/Agilent YEP format
1000584-mzML format
1000590-contact affiliation
1000602-Shimadzu MALDI-TOF instrument model
1000613-DTA format
1000614-ProteinLynx Global Server mass spectrum XML format
1000615-ProteoWizard software
1000650-Proteome Discoverer
1000652-4800 Plus MALDI TOF/TOF
1000672-Cliquid
1000677-6520A Quadrupole Time-of-Flight LC/MS
1000690-SCIEX software
1000697-Bruker Daltonics HCT Series
1000742-Bioworks SRF format
1000744-selected ion m/z
1000810-ion current chromatogram
1000815-Bruker BAF format
1000816-Bruker U2 format
1000825-Bruker FID format
1000856-LTQ Velos/ETD
1000931-QTRAP 5500
1000932-TripleTOF 5600
1001062-Mascot MGF format
1001208-SEQUEST
1001245-PerSeptive PKS format
1001246-SCIEX API III format
1001247-Bruker XML format
1001369-text format
1001466-MS2 format
1001476-X\\!Tandem
1001480-SCIEX TOF/TOF nativeID format
1001481-SCIEX TOF/TOF database
1001482-5800 TOF/TOF
1001483-SCIEX TOF/TOF Series Explorer Software
1001509-Agilent MassHunter format
1001526-spectrum from database integer nativeID format
1001532-spectrum from database string nativeID format
1001557-Shimadzu Corporation software
1001559-SCIEX TOF/TOF T2D nativeID format
1001560-SCIEX TOF/TOF T2D format
1001796-UNIFY
1001881-mz5 format
1001910-Orbitrap Elite
1001984-Ascore software
1002077-impact
1002132-TOPP NoiseFilterGaussian
1002133-TOPP NoiseFilterSGolay
1002135-TOPP PeakPickerHiRes
1002136-TOPP PeakPickerWavelet
1002138-TOPP SpectraFilterBernNorm
1002139-TOPP SpectraFilterMarkerMower
1002140-TOPP SpectraFilterNLargest
1002141-TOPP SpectraFilterNormalizer
1002142-TOPP SpectraFilterParentPeakMower
1002143-TOPP SpectraFilterScaler
1002144-TOPP SpectraFilterSqrtMower
1002145-TOPP SpectraFilterThresholdMower
1002146-TOPP SpectraFilterWindowMower
1002148-TOPP MapAlignerIdentification
1002149-TOPP MapAlignerPoseClustering
1002150-TOPP MapAlignerSpectrum
1002274-SQ Detector 2
1002302-Bruker Container format
1002342-mzmine
1002385-SCiLS Lab format
1002729-Xevo G2-XS Tof
1002833-alternating polarity acquisition
1003096-Orbitrap Velos Pro
1003122-rapifleX";

/// The name of today of a header term, or `name` when it did not change.
pub(crate) fn current_name<'a>(acc: &str, name: &'a str) -> &'a str {
    let digits = acc.strip_prefix("MS:").filter(|d| d.len() == 7);
    digits
        .and_then(|d| RENAMED.lines().find(|l| l.starts_with(d)))
        .and_then(|l| l.get(8..))
        .unwrap_or(name)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    #[test]
    fn a_renamed_term_has_the_name_the_check_wants() {
        for line in RENAMED.lines() {
            let acc = format!("MS:{}", &line[..7]);
            let one = format!(
                "<mzML xmlns=\"http://psi.hupo.org/ms/mzml\"><cvList count=\"1\"><cv id=\"MS\" URI=\"u\"/></cvList><cvParam cvRef=\"MS\" accession=\"{acc}\" name=\"{}\"/></mzML>",
                current_name(&acc, "old")
            );
            let r = mzlab_core::mzml_validate::validate(one.as_bytes()).unwrap();
            let bad = r.problems.iter().find(|p| p.path.contains("cvParam"));
            assert!(bad.is_none(), "{bad:?}");
        }
        assert_eq!(current_name("MS:1000484", "orbitrap"), "orbitrap");
    }
}
