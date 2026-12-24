//! Reference-genome recognition (pinned `cnvpytor.genome.Genome`, `genome.py`).
//!
//! Source revision: CNVpytor `909cfae1c8b4d3fae4e9f7442b9f19f485104ad6` (`genome.py` built-in tables).

use crate::bam::Header;

/// Pinned human and KN99 reference builds (`Genome.reference_genomes` insertion order).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReferenceGenome {
    Hg19,
    Hg38,
    Chm13,
    Chm13V11,
    Kn99,
}

impl ReferenceGenome {
    /// Stable id stored in CNVpytor metadata and Python configuration.
    pub const fn id(self) -> &'static str {
        match self {
            Self::Hg19 => "hg19",
            Self::Hg38 => "hg38",
            Self::Chm13 => "chm13",
            Self::Chm13V11 => "chm13v1.1",
            Self::Kn99 => "kn99",
        }
    }

    /// Parse a metadata label (case-sensitive, pinned spellings only).
    pub fn from_id(id: &str) -> Option<Self> {
        match id {
            "hg19" => Some(Self::Hg19),
            "hg38" => Some(Self::Hg38),
            "chm13" => Some(Self::Chm13),
            "chm13v1.1" => Some(Self::Chm13V11),
            "kn99" => Some(Self::Kn99),
            _ => None,
        }
    }

    const fn table(self) -> &'static GenomeTable {
        match self {
            Self::Hg19 => &GENOME_TABLES[0],
            Self::Hg38 => &GENOME_TABLES[1],
            Self::Chm13 => &GENOME_TABLES[2],
            Self::Chm13V11 => &GENOME_TABLES[3],
            Self::Kn99 => &GENOME_TABLES[4],
        }
    }
}

/// Autosome / sex / MT / unclassified (Python `is_autosome` / `is_sex_chrom` / `is_mt_chrom`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ChromosomeKind {
    Autosome,
    Sex,
    Mitochondrial,
    Other,
}

/// `True` when `header` matches a pinned reference build on a non-MT contig pair.
pub fn recognized(header: &Header) -> bool {
    detect_genome(header).is_some()
}

/// Pinned `Genome.detect_genome(names, lengths)` without mutating global Python state.
pub fn detect_genome(header: &Header) -> Option<ReferenceGenome> {
    GENOME_TABLES
        .iter()
        .find(|table| genome_matches_header(table, header))
        .map(|table| table.genome)
}

/// Pinned classification with optional detected build (`Genome.is_*` family).
pub fn classify(genome: Option<ReferenceGenome>, name: &str) -> ChromosomeKind {
    if let Some(build) = genome {
        return lookup_kind(build, name).unwrap_or(ChromosomeKind::Other);
    }
    if undetected_mt(name) {
        return ChromosomeKind::Mitochondrial;
    }
    if undetected_sex(name) {
        return ChromosomeKind::Sex;
    }
    if undetected_autosome(name) {
        return ChromosomeKind::Autosome;
    }
    ChromosomeKind::Other
}

/// Pinned `Genome.canonical_chrom_name`.
pub fn canonical_chrom_name(name: &str) -> String {
    let mut cname = name
        .to_uppercase()
        .replace("CHROMOSOME", "")
        .replace("CHROM", "")
        .replace("CHR", "");
    if cname == "MT" {
        cname = "M".to_string();
    }
    if let Some(suffix) = cname.strip_prefix("NC_")
        && let Some(chrom_num) = accession_number(suffix.trim())
        && chrom_num.is_finite()
    {
        let chrom_int = chrom_num as i64;
        cname = match chrom_int {
            n if n <= 22 => n.to_string(),
            23 => "X".to_string(),
            24 => "Y".to_string(),
            12_920 => "M".to_string(),
            _ => cname,
        };
    }
    cname
}

fn accession_number(number: &str) -> Option<f64> {
    // Python float() accepts underscores only between decimal digits.
    let bytes = number.as_bytes();
    for (i, _) in number.match_indices('_') {
        if i == 0
            || !bytes[i - 1].is_ascii_digit()
            || !bytes.get(i + 1).is_some_and(u8::is_ascii_digit)
        {
            return None;
        }
    }
    number.replace('_', "").parse().ok()
}

/// Pinned `Genome.extended_chrom_name`.
pub fn extended_chrom_name(name: &str) -> String {
    format!("chr{}", canonical_chrom_name(name))
}

/// Pinned `IO.rd_chromosome_name` (`io.py:936`).
pub fn rd_chromosome_name<'a>(names: &'a [String], name: &str) -> Option<&'a str> {
    if let Some(entry) = names.iter().find(|n| n.as_str() == name) {
        return Some(entry.as_str());
    }
    let extended = extended_chrom_name(name);
    if let Some(entry) = names.iter().find(|n| n.as_str() == extended) {
        return Some(entry.as_str());
    }
    let canonical = canonical_chrom_name(name);
    if let Some(entry) = names.iter().find(|n| n.as_str() == canonical) {
        return Some(entry.as_str());
    }
    let name_canonical = canonical.as_str();
    names
        .iter()
        .find(|rdc| canonical_chrom_name(rdc) == name_canonical)
        .map(String::as_str)
}

pub(crate) fn is_mt_chrom_name(name: &str) -> bool {
    let c = canonical_chrom_name(name);
    c == "M" || c == "MT"
}

struct GenomeTable {
    genome: ReferenceGenome,
    chromosomes: &'static [ChromosomeEntry],
}

struct ChromosomeEntry {
    name: &'static str,
    length: u64,
    kind: ChromosomeKind,
}

const fn chr_entry(name: &'static str, length: u64, tag: char) -> ChromosomeEntry {
    ChromosomeEntry {
        name,
        length,
        kind: match tag {
            'S' => ChromosomeKind::Sex,
            'M' => ChromosomeKind::Mitochondrial,
            _ => ChromosomeKind::Autosome,
        },
    }
}

fn genome_matches_header(table: &GenomeTable, header: &Header) -> bool {
    let mut checked = false;
    let mut found = true;
    for (name, length) in header {
        if is_mt_chrom_name(name) {
            continue;
        }
        if let Some(expected) = expected_length(table.chromosomes, name) {
            checked = true;
            found = found && *length == expected;
        }
    }
    checked && found
}

fn expected_length(chromosomes: &[ChromosomeEntry], name: &str) -> Option<u64> {
    lookup_entry(chromosomes, name).map(|entry| entry.length)
}

fn lookup_entry<'a>(chromosomes: &'a [ChromosomeEntry], name: &str) -> Option<&'a ChromosomeEntry> {
    chromosomes
        .iter()
        .find(|entry| entry.name == name)
        .or_else(|| {
            let extended = extended_chrom_name(name);
            chromosomes.iter().find(|entry| entry.name == extended)
        })
}

fn lookup_kind(genome: ReferenceGenome, name: &str) -> Option<ChromosomeKind> {
    let table = genome.table();
    let extended = extended_chrom_name(name);
    table
        .chromosomes
        .iter()
        .find(|entry| entry.name == extended)
        .or_else(|| table.chromosomes.iter().find(|entry| entry.name == name))
        .map(|entry| entry.kind)
}

fn undetected_mt(name: &str) -> bool {
    matches!(canonical_chrom_name(name).as_str(), "M" | "MT")
}

fn undetected_sex(name: &str) -> bool {
    matches!(canonical_chrom_name(name).as_str(), "X" | "Y" | "SEX")
}

fn undetected_autosome(name: &str) -> bool {
    !undetected_sex(name)
        && !undetected_mt(name)
        && !name.to_uppercase().contains("GL")
        && !name.to_uppercase().contains("NC")
}

const HG19: &[ChromosomeEntry] = &[
    chr_entry("chr1", 249_250_621, 'A'),
    chr_entry("chr2", 243_199_373, 'A'),
    chr_entry("chr3", 198_022_430, 'A'),
    chr_entry("chr4", 191_154_276, 'A'),
    chr_entry("chr5", 180_915_260, 'A'),
    chr_entry("chr6", 171_115_067, 'A'),
    chr_entry("chr7", 159_138_663, 'A'),
    chr_entry("chr8", 146_364_022, 'A'),
    chr_entry("chr9", 141_213_431, 'A'),
    chr_entry("chr10", 135_534_747, 'A'),
    chr_entry("chr11", 135_006_516, 'A'),
    chr_entry("chr12", 133_851_895, 'A'),
    chr_entry("chr13", 115_169_878, 'A'),
    chr_entry("chr14", 107_349_540, 'A'),
    chr_entry("chr15", 102_531_392, 'A'),
    chr_entry("chr16", 90_354_753, 'A'),
    chr_entry("chr17", 81_195_210, 'A'),
    chr_entry("chr18", 78_077_248, 'A'),
    chr_entry("chr19", 59_128_983, 'A'),
    chr_entry("chr20", 63_025_520, 'A'),
    chr_entry("chr21", 48_129_895, 'A'),
    chr_entry("chr22", 51_304_566, 'A'),
    chr_entry("chrX", 155_270_560, 'S'),
    chr_entry("chrY", 59_373_566, 'S'),
    chr_entry("chrM", 16_571, 'M'),
];

const HG38: &[ChromosomeEntry] = &[
    chr_entry("chr1", 248_956_422, 'A'),
    chr_entry("chr2", 242_193_529, 'A'),
    chr_entry("chr3", 198_295_559, 'A'),
    chr_entry("chr4", 190_214_555, 'A'),
    chr_entry("chr5", 181_538_259, 'A'),
    chr_entry("chr6", 170_805_979, 'A'),
    chr_entry("chr7", 159_345_973, 'A'),
    chr_entry("chr8", 145_138_636, 'A'),
    chr_entry("chr9", 138_394_717, 'A'),
    chr_entry("chr10", 133_797_422, 'A'),
    chr_entry("chr11", 135_086_622, 'A'),
    chr_entry("chr12", 133_275_309, 'A'),
    chr_entry("chr13", 114_364_328, 'A'),
    chr_entry("chr14", 107_043_718, 'A'),
    chr_entry("chr15", 101_991_189, 'A'),
    chr_entry("chr16", 90_338_345, 'A'),
    chr_entry("chr17", 83_257_441, 'A'),
    chr_entry("chr18", 80_373_285, 'A'),
    chr_entry("chr19", 58_617_616, 'A'),
    chr_entry("chr20", 64_444_167, 'A'),
    chr_entry("chr21", 46_709_983, 'A'),
    chr_entry("chr22", 50_818_468, 'A'),
    chr_entry("chrX", 156_040_895, 'S'),
    chr_entry("chrY", 57_227_415, 'S'),
    chr_entry("chrM", 16_569, 'M'),
];

const CHM13: &[ChromosomeEntry] = &[
    chr_entry("chr1", 248_387_328, 'A'),
    chr_entry("chr2", 242_696_752, 'A'),
    chr_entry("chr3", 201_105_948, 'A'),
    chr_entry("chr4", 193_574_945, 'A'),
    chr_entry("chr5", 182_045_439, 'A'),
    chr_entry("chr6", 172_126_628, 'A'),
    chr_entry("chr7", 160_567_428, 'A'),
    chr_entry("chr8", 146_259_331, 'A'),
    chr_entry("chr9", 150_617_247, 'A'),
    chr_entry("chr10", 134_758_134, 'A'),
    chr_entry("chr11", 135_127_769, 'A'),
    chr_entry("chr12", 133_324_548, 'A'),
    chr_entry("chr13", 113_566_686, 'A'),
    chr_entry("chr14", 101_161_492, 'A'),
    chr_entry("chr15", 99_753_195, 'A'),
    chr_entry("chr16", 96_330_374, 'A'),
    chr_entry("chr17", 84_276_897, 'A'),
    chr_entry("chr18", 80_542_538, 'A'),
    chr_entry("chr19", 61_707_364, 'A'),
    chr_entry("chr20", 66_210_255, 'A'),
    chr_entry("chr21", 45_090_682, 'A'),
    chr_entry("chr22", 51_324_926, 'A'),
    chr_entry("chrX", 154_259_566, 'S'),
    chr_entry("chrY", 62_460_029, 'S'),
    chr_entry("chrMT", 16_569, 'M'),
];

const CHM13_V1_1: &[ChromosomeEntry] = &[
    chr_entry("chr1", 248_387_328, 'A'),
    chr_entry("chr2", 242_696_752, 'A'),
    chr_entry("chr3", 201_105_948, 'A'),
    chr_entry("chr4", 193_574_945, 'A'),
    chr_entry("chr5", 182_045_439, 'A'),
    chr_entry("chr6", 172_126_628, 'A'),
    chr_entry("chr7", 160_567_428, 'A'),
    chr_entry("chr8", 146_259_331, 'A'),
    chr_entry("chr9", 150_617_247, 'A'),
    chr_entry("chr10", 134_758_134, 'A'),
    chr_entry("chr11", 135_127_769, 'A'),
    chr_entry("chr12", 133_324_548, 'A'),
    chr_entry("chr13", 113_566_686, 'A'),
    chr_entry("chr14", 101_161_492, 'A'),
    chr_entry("chr15", 99_753_195, 'A'),
    chr_entry("chr16", 96_330_374, 'A'),
    chr_entry("chr17", 84_276_897, 'A'),
    chr_entry("chr18", 80_542_538, 'A'),
    chr_entry("chr19", 61_707_364, 'A'),
    chr_entry("chr20", 66_210_255, 'A'),
    chr_entry("chr21", 45_090_682, 'A'),
    chr_entry("chr22", 51_324_926, 'A'),
    chr_entry("chrX", 154_259_566, 'S'),
    chr_entry("chrY", 57_227_415, 'S'),
    chr_entry("chrMT", 16_569, 'M'),
];

const KN99: &[ChromosomeEntry] = &[
    chr_entry("CP022321.1", 2_291_500, 'A'),
    chr_entry("CP022322.1", 1_621_676, 'A'),
    chr_entry("CP022323.1", 1_574_972, 'A'),
    chr_entry("CP022324.1", 1_084_805, 'A'),
    chr_entry("CP022325.1", 1_814_975, 'A'),
    chr_entry("CP022326.1", 1_422_463, 'A'),
    chr_entry("CP022327.1", 1_399_209, 'A'),
    chr_entry("CP022328.1", 1_398_693, 'A'),
    chr_entry("CP022329.1", 1_186_813, 'A'),
    chr_entry("CP022330.1", 1_059_962, 'A'),
    chr_entry("CP022331.1", 1_562_107, 'A'),
    chr_entry("CP022332.1", 774_060, 'A'),
    chr_entry("CP022333.1", 756_017, 'A'),
    chr_entry("CP022334.1", 942_472, 'A'),
    chr_entry("CP022335.1", 24_923, 'M'),
];

const GENOME_TABLES: &[GenomeTable] = &[
    GenomeTable {
        genome: ReferenceGenome::Hg19,
        chromosomes: HG19,
    },
    GenomeTable {
        genome: ReferenceGenome::Hg38,
        chromosomes: HG38,
    },
    GenomeTable {
        genome: ReferenceGenome::Chm13,
        chromosomes: CHM13,
    },
    GenomeTable {
        genome: ReferenceGenome::Chm13V11,
        chromosomes: CHM13_V1_1,
    },
    GenomeTable {
        genome: ReferenceGenome::Kn99,
        chromosomes: KN99,
    },
];

#[cfg(test)]
mod tests {
    use super::*;

    use crate::test_support::cases_dir;

    fn hg19_chr1_len() -> u64 {
        249_250_621
    }

    fn hg38_nc_len() -> u64 {
        248_956_422
    }

    #[test]
    fn canonical_name_1_matches_hg19() {
        let header = vec![("1".to_string(), hg19_chr1_len())];
        assert!(recognized(&header));
    }

    #[test]
    fn chromosome1_alias_matches_hg19() {
        let header = vec![("chromosome1".to_string(), hg19_chr1_len())];
        assert!(recognized(&header));
    }

    #[test]
    fn nc_000001_11_matches_hg38() {
        let header = vec![("NC_000001.11".to_string(), hg38_nc_len())];
        assert!(recognized(&header));
    }

    #[test]
    fn conflicting_chr2_length_rejects() {
        let header = vec![
            ("chr1".to_string(), hg19_chr1_len()),
            ("chr2".to_string(), 1),
        ];
        assert!(!recognized(&header));
    }

    #[test]
    fn conflicting_second_contig_with_valid_chr1_rejects() {
        let header = vec![
            ("chr1".to_string(), hg19_chr1_len()),
            ("chr2".to_string(), 243_199_373 + 1),
        ];
        assert!(!recognized(&header));
    }

    #[test]
    fn extra_unrelated_contig_still_recognizes_hg19() {
        let header = vec![
            ("chr1".to_string(), hg19_chr1_len()),
            ("unrelated_extra".to_string(), 1),
        ];
        assert!(recognized(&header));
    }

    #[test]
    fn mt_only_header_not_recognized() {
        let header = crate::bam::inspect(&cases_dir().join("MT.bam")).expect("MT.bam inspect");
        assert!(!recognized(&header));
    }

    #[test]
    fn partial_hg19_fixture_recognized() {
        let header =
            crate::bam::inspect(&cases_dir().join("partial_hg19.bam")).expect("partial inspect");
        assert_eq!(header, vec![("chr1".to_string(), hg19_chr1_len())]);
        assert!(recognized(&header));
    }

    #[test]
    fn cp022335_1_literal_length_recognized_despite_m_metadata() {
        let header = vec![("CP022335.1".to_string(), 24_923)];
        assert!(recognized(&header));
    }
}
