//! Explicitly enabled, fixed-host Ensembl annotations.
use cnvpytor_core::{
    Error, Result,
    genome::ReferenceGenome,
    store::{reference, reports::AnnotateCallback},
};
use serde_json::Value;
use std::{cell::RefCell, collections::HashMap, time::Duration};

fn invalid() -> Error {
    Error::SnpInput("Invalid Ensembl response".into())
}

fn describe(body: &str, start: i64, end: i64) -> Result<String> {
    let data: Value = serde_json::from_str(body).map_err(|_| invalid())?;
    if data.get("error").is_some() {
        return Ok("No information".into());
    }
    let mut genes = Vec::new();
    for item in data.as_array().ok_or_else(invalid)? {
        if item["biotype"] != "protein_coding" {
            continue;
        }
        let from = item["start"].as_i64().ok_or_else(invalid)?;
        let to = item["end"].as_i64().ok_or_else(invalid)?;
        let pos = if from > start && to < end {
            "inside"
        } else if from < start && to > end {
            "cover"
        } else if from < start {
            "intersect left"
        } else {
            "intersect right"
        };
        let id = item["id"].as_str().ok_or_else(invalid)?;
        let name = item["external_name"].as_str().unwrap_or(id);
        if name.contains(char::is_control) || id.contains(char::is_control) {
            return Err(invalid());
        }
        genes.push(format!("{name} ({id} {pos})"));
    }
    Ok(genes.join(", "))
}

pub(super) fn callback(file: &hdf5::File) -> Result<Box<AnnotateCallback>> {
    let host = match reference::read_reference_selection(file)?.0 {
        Some(ReferenceGenome::Hg19) => "grch37.rest.ensembl.org",
        Some(ReferenceGenome::Hg38) => "rest.ensembl.org",
        None => {
            return Err(Error::SnpInput(
                "TypeError: argument of type 'NoneType' is not iterable".into(),
            ));
        }
        _ => {
            return Err(Error::SnpInput(
                "AttributeError: 'Annotator' object has no attribute 'reference_genome'".into(),
            ));
        }
    };
    let agent: ureq::Agent = ureq::Agent::config_builder()
        .max_redirects(0)
        .http_status_as_error(false)
        .timeout_global(Some(Duration::from_secs(20)))
        .build()
        .into();
    let cache = RefCell::new(HashMap::<String, String>::new());
    Ok(Box::new(move |chrom, start, end| {
        if chrom.is_empty()
            || !chrom
                .bytes()
                .all(|v| v.is_ascii_alphanumeric() || matches!(v, b'_' | b'.' | b'-'))
        {
            return Err(Error::InvalidInput(
                "invalid chromosome in annotation".into(),
            ));
        }
        let region = format!("{chrom}:{start}-{end}");
        if let Some(info) = cache.borrow().get(&region) {
            return Ok(info.clone());
        }
        let url = format!(
            "https://{host}/overlap/region/human/{region}?content-type=application/json;feature=gene;"
        );
        let body = agent
            .get(url)
            .call()
            .and_then(|mut r| r.body_mut().read_to_string())
            .map_err(|e| Error::SnpInput(format!("Ensembl: {e}")))?;
        let info = describe(&body, start, end)?;
        cache.borrow_mut().insert(region, info.clone());
        Ok(info)
    }))
}

#[test]
fn local_ensembl_responses() {
    let json = r#"[{"id":"a","biotype":"protein_coding","start":11,"end":19},
    {"id":"b","external_name":"B","biotype":"protein_coding","start":1,"end":21},
    {"id":"c","biotype":"lncRNA"},
    {"id":"d","biotype":"protein_coding","start":9,"end":20},
    {"id":"e","biotype":"protein_coding","start":10,"end":21}]"#;
    assert_eq!(
        describe(json, 10, 20).unwrap(),
        "a (a inside), B (b cover), d (d intersect left), e (e intersect right)"
    );
    assert_eq!(
        describe(r#"{"error":"no region"}"#, 1, 2).unwrap(),
        "No information"
    );
    assert!(describe("invalid", 1, 2).is_err());
    let unsafe_id = r#"[{"id":"a\tb","biotype":"protein_coding","start":1,"end":5}]"#;
    assert!(describe(unsafe_id, 1, 2).is_err());
}
