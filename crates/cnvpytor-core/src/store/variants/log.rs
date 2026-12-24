//! Pinned `cnvpytor.io` / `cnvpytor.root` log lines for SNP import.

pub fn saving(
    log: fn(&str, &str, &str),
    callset: Option<&str>,
    chrom: &str,
    count: usize,
    update: bool,
) {
    match (callset, update) {
        (None, false) => log(
            "io",
            "INFO",
            &format!("Saving SNP data for chromosome '{chrom}'. Number of variants: {count}."),
        ),
        (None, true) => log(
            "io",
            "INFO",
            &format!("Updating SNP data for chromosome '{chrom}'. Number of variants: {count}."),
        ),
        (Some(name), false) => log(
            "io",
            "INFO",
            &format!(
                "Saving somatic '{name}' SNV data for chromosome '{chrom}'. Number of variants: {count}."
            ),
        ),
        (Some(name), true) => log(
            "io",
            "INFO",
            &format!(
                "Updating somatic '{name}' SNV data for chromosome '{chrom}'. Number of variants: {count}."
            ),
        ),
    }
}
