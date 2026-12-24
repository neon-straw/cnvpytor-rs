//! Chromosome names and aliases for the supported genome assemblies.
use cnvpytor_core::genome::{
    ChromosomeKind, ReferenceGenome, canonical_chrom_name, classify, detect_genome,
    extended_chrom_name, rd_chromosome_name,
};

#[test]
fn genome_context_changes_the_classification_of_kn99_mt() {
    let header = vec![("CP022335.1".to_string(), 24923)];
    let build = detect_genome(&header).unwrap();
    assert_eq!(build.id(), "kn99");
    assert_eq!(classify(None, "CP022335.1"), ChromosomeKind::Autosome);
    assert_eq!(
        classify(Some(build), "CP022335.1"),
        ChromosomeKind::Mitochondrial
    );
    assert!(ReferenceGenome::from_id("unknown").is_none());
}

#[test]
fn rd_alias_order_matches_io() {
    let names = ["chromosome1", "1", "chr1"].map(String::from);
    assert_eq!(rd_chromosome_name(&names, "1"), Some("1"));
    assert_eq!(rd_chromosome_name(&names, "NC_000001.11"), Some("chr1"));
    assert_eq!(rd_chromosome_name(&names, "decoy"), None);
}

#[test]
fn python_genome_matrix() {
    let data = include_str!("../../../tests/fixtures/names.tsv");
    assert_eq!(data.lines().count(), 573);
    for row in data.lines() {
        let fields: Vec<_> = row.split('\t').collect();
        match fields.as_slice() {
            ["detect", _case, names, result] => {
                let header = names
                    .split_terminator(',')
                    .map(|pair| {
                        let (name, len) = pair.split_once(':').unwrap();
                        (name.to_owned(), len.parse().unwrap())
                    })
                    .collect();
                assert_eq!(
                    detect_genome(&header).map(|g| g.id()).unwrap_or("-"),
                    *result,
                    "{row}"
                );
            }
            ["class", build, name, canonical, extended, kind] => {
                let genome = if *build == "-" {
                    None
                } else {
                    Some(ReferenceGenome::from_id(build).unwrap())
                };
                assert_eq!(canonical_chrom_name(name), *canonical, "{row}");
                assert_eq!(extended_chrom_name(name), *extended, "{row}");
                let actual = match classify(genome, name) {
                    ChromosomeKind::Autosome => "A",
                    ChromosomeKind::Sex => "S",
                    ChromosomeKind::Mitochondrial => "M",
                    ChromosomeKind::Other => "-",
                };
                assert_eq!(actual, *kind, "{row}");
            }
            ["rd", list, name, result] => {
                let names: Vec<_> = list.split_terminator(',').map(str::to_owned).collect();
                assert_eq!(
                    rd_chromosome_name(&names, name).unwrap_or("-"),
                    *result,
                    "{row}"
                );
            }
            _ => panic!("bad fixture {row}"),
        }
    }
}
