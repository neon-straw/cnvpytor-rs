//! CN / mosaic model scoring (`root.py` `call_baf` genotype stage).

use super::super::snp::Selection;
use super::math::{likelihood_of_baf, normal_pdf, rcounts_baf_pval, t_test_1_sample};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EventKind {
    Both,
    Mosaic,
    Germline,
}

pub struct SegmentEvent {
    pub chrom: String,
    pub start: i64,
    pub end: i64,
    pub size: i64,
    pub baf: f64,
    pub baf_pval: f64,
    pub q0: f64,
    pub p_n: f64,
    pub p_ns: f64,
    pub p_p: f64,
    pub hets: u64,
    pub homs: u64,
    pub segment: usize,
}

pub struct ScoredCall {
    pub etype: &'static str,
    pub event: SegmentEvent,
    pub cnv: f64,
    pub pval: f64,
    pub lh_del: f64,
    pub lh_loh: f64,
    pub lh_dup: f64,
    pub bins: usize,
    pub models: Vec<[f64; 5]>,
}

/// One printed row (no trailing newline).
#[allow(clippy::too_many_arguments)]
pub fn format_call_row(
    etype: &str,
    event: &SegmentEvent,
    cnv: f64,
    pval: f64,
    lh_del: f64,
    lh_loh: f64,
    lh_dup: f64,
    bin_size: i64,
    bins: usize,
    models: &[[f64; 5]; 2],
) -> String {
    format!(
        "{etype}\t{chr}:{start}-{end}\t{size}\t{cnv:.4}\t{pval}\t{lh_del}\t{lh_loh}\t{lh_dup}\t\
{q0:.4}\t{pN:.4}\t{pNS:.4}\t{pP:.4}\t{bin_size}\t{bins}\t{baf:.4}\t{pval}\t{baf_p}\t\
{hets}\t{homs}\t{cn0}\tCN{cn1}/CN{cn2}\t{lh0}\t{cf0:.4}\t{cn0b}\tCN{cn1b}/CN{cn2b}\t{lh1}\t{cf1:.4}",
        pval = crate::calling::scientific(pval),
        lh_del = crate::calling::scientific(lh_del),
        lh_loh = crate::calling::scientific(lh_loh),
        lh_dup = crate::calling::scientific(lh_dup),
        chr = event.chrom,
        start = event.start,
        end = event.end,
        size = event.size,
        q0 = event.q0,
        pN = event.p_n,
        pNS = event.p_ns,
        pP = event.p_p,
        baf = event.baf,
        baf_p = crate::calling::scientific(event.baf_pval),
        hets = event.hets,
        homs = event.homs,
        cn0 = models[0][0] as i64,
        cn1 = models[0][1] as i64,
        cn2 = models[0][2] as i64,
        lh0 = crate::calling::scientific(models[0][3]),
        cf0 = models[0][4],
        cn0b = models[1][0] as i64,
        cn1b = models[1][1] as i64,
        cn2b = models[1][2] as i64,
        lh1 = crate::calling::scientific(models[1][3]),
        cf1 = models[1][4],
    )
}

type ModelRow = [f64; 5];

#[allow(clippy::too_many_arguments)]
pub fn score_unphased(
    gstat_rd: &[f64],
    gstat_error: &[f64],
    gstat_lh: &[Vec<f64>],
    gstat_baf: &[f64],
    gstat_n: &[usize],
    events: &[SegmentEvent],
    fitm: f64,
    max_cn: usize,
    min_cell: f64,
    threshold: f64,
    event: EventKind,
    bin_size: i64,
) -> Vec<ScoredCall> {
    let points = (1000. * (1. - min_cell)).floor() as usize;
    let points = points.max(1);
    let x: Vec<f64> = (0..points)
        .map(|i| {
            if points > 1 && i + 1 == points {
                1.
            } else {
                min_cell + ((1. - min_cell) / (points - 1).max(1) as f64) * i as f64
            }
        })
        .collect();
    let mut master: Vec<Vec<ModelRow>> = vec![Vec::new(); gstat_rd.len()];
    let mut germline: Vec<Vec<ModelRow>> = vec![Vec::new(); gstat_rd.len()];
    for cn in (0..=max_cn as i64).rev() {
        for h1 in 0..=(cn / 2) {
            let h2 = cn - h1;
            let mrd: Vec<f64> = x.iter().map(|&xv| 1. - xv + xv * cn as f64 / 2.).collect();
            let g_mrd = cn as f64 / 2.;
            let (g_mbaf, mbaf): (f64, Vec<f64>) = if cn > 0 {
                let g_mbaf = 0.5 - (h1 as f64 / (h1 + h2) as f64);
                let mbaf = x
                    .iter()
                    .map(|&xv| {
                        0.5 - (1. - xv + xv * h1 as f64) / (2. - 2. * xv + (h1 + h2) as f64 * xv)
                    })
                    .collect();
                (g_mbaf, mbaf)
            } else {
                (0., vec![0.; x.len()])
            };
            for ei in 0..gstat_rd.len() {
                let g_lh = normal_pdf(gstat_rd[ei], 1., g_mrd * fitm, gstat_error[ei])
                    * likelihood_of_baf(&gstat_lh[ei], 0.5 + g_mbaf);
                germline[ei].push([cn as f64, h1 as f64, h2 as f64, g_lh, 1.]);
                let mut slh = 0.;
                let mut max_lh = 0.;
                let mut max_x = 0.;
                for (mi, &mrdv) in mrd.iter().enumerate() {
                    let baf = mbaf[mi];
                    if baf.is_finite() {
                        let tmpl = normal_pdf(gstat_rd[ei], 1., mrdv * fitm, gstat_error[ei])
                            * likelihood_of_baf(&gstat_lh[ei], 0.5 + baf);
                        slh += tmpl;
                        if tmpl > max_lh {
                            max_lh = tmpl;
                            max_x = x[mi];
                        }
                    }
                }
                master[ei].push([cn as f64, h1 as f64, h2 as f64, slh / x.len() as f64, max_x]);
            }
        }
    }
    pick_calls(
        master,
        germline,
        gstat_rd,
        gstat_error,
        gstat_baf,
        gstat_n,
        events,
        fitm,
        threshold,
        event,
        bin_size,
        false,
        Selection {
            mask: false,
            id: false,
            phase: false,
        },
    )
}

#[allow(clippy::too_many_arguments)]
pub fn score_phased(
    gstat_rd: &[f64],
    gstat_error: &[f64],
    gstat_rc: &[(u64, u64)],
    gstat_baf: &[f64],
    gstat_n: &[usize],
    events: &[SegmentEvent],
    fitm: f64,
    max_cn: usize,
    min_cell: f64,
    threshold: f64,
    event: EventKind,
    bin_size: i64,
) -> Vec<ScoredCall> {
    let points = (1000. * (1. - min_cell)).floor() as usize;
    let points = points.max(1);
    let x: Vec<f64> = (0..points)
        .map(|i| {
            if points > 1 && i + 1 == points {
                1.
            } else {
                min_cell + ((1. - min_cell) / (points - 1).max(1) as f64) * i as f64
            }
        })
        .collect();
    let nb = 3000usize;
    let mut beta_table: Vec<Vec<f64>> = vec![Vec::new(); gstat_rd.len()];
    for (ei, rc) in gstat_rc.iter().enumerate() {
        beta_table[ei] = (0..nb)
            .map(|i| {
                super::math::betapdf(i as f64 * (1.0 / (nb - 1) as f64), rc.0 as f64, rc.1 as f64)
            })
            .collect();
    }
    let mut master: Vec<Vec<ModelRow>> = vec![Vec::new(); gstat_rd.len()];
    let mut germline: Vec<Vec<ModelRow>> = vec![Vec::new(); gstat_rd.len()];
    for cn in (0..=max_cn as i64).rev() {
        for h1 in 0..=cn {
            let h2 = cn - h1;
            let mrd: Vec<f64> = x.iter().map(|&xv| 1. - xv + xv * cn as f64 / 2.).collect();
            let g_mrd = cn as f64 / 2.;
            let (g_mbaf, mbaf): (f64, Vec<f64>) = if cn > 0 {
                let g_mbaf = 0.5 - (h1 as f64 / (h1 + h2) as f64);
                let mbaf = x
                    .iter()
                    .map(|&xv| {
                        0.5 - (1. - xv + xv * h1 as f64) / (2. - 2. * xv + (h1 + h2) as f64 * xv)
                    })
                    .collect();
                (g_mbaf, mbaf)
            } else {
                (0., vec![0.; x.len()])
            };
            for ei in 0..gstat_rd.len() {
                let g_lh = normal_pdf(gstat_rd[ei], 1., g_mrd * fitm, gstat_error[ei])
                    * super::math::betapdf(
                        0.5 + g_mbaf,
                        gstat_rc[ei].0 as f64,
                        gstat_rc[ei].1 as f64,
                    );
                germline[ei].push([cn as f64, h1 as f64, h2 as f64, g_lh, 1.]);
                let mut slh = 0.;
                let mut max_lh = 0.;
                let mut max_x = 0.;
                for (mi, &mrdv) in mrd.iter().enumerate() {
                    let baf = mbaf[mi];
                    if baf.is_finite() {
                        let idx = ((0.5 + baf) * (nb - 1) as f64).round_ties_even() as usize;
                        let idx = idx.min(nb - 1);
                        let tmpl = normal_pdf(gstat_rd[ei], 1., mrdv * fitm, gstat_error[ei])
                            * beta_table[ei][idx];
                        slh += tmpl;
                        if tmpl > max_lh {
                            max_lh = tmpl;
                            max_x = x[mi];
                        }
                    }
                }
                master[ei].push([cn as f64, h1 as f64, h2 as f64, slh / x.len() as f64, max_x]);
            }
        }
    }
    pick_calls(
        master,
        germline,
        gstat_rd,
        gstat_error,
        gstat_baf,
        gstat_n,
        events,
        fitm,
        threshold,
        event,
        bin_size,
        true,
        Selection {
            mask: false,
            id: false,
            phase: true,
        },
    )
}

#[allow(clippy::too_many_arguments)]
fn pick_calls(
    mut master: Vec<Vec<ModelRow>>,
    mut germline: Vec<Vec<ModelRow>>,
    gstat_rd: &[f64],
    gstat_error: &[f64],
    gstat_baf: &[f64],
    gstat_n: &[usize],
    events: &[SegmentEvent],
    fitm: f64,
    threshold: f64,
    event: EventKind,
    bin_size: i64,
    phased: bool,
    _sel: Selection,
) -> Vec<ScoredCall> {
    for ei in 0..gstat_rd.len() {
        if master[ei].is_empty() || germline[ei].is_empty() {
            continue;
        }
        sort_by_lh_desc(&mut master[ei]);
        sort_by_lh_desc(&mut germline[ei]);
        if event == EventKind::Germline {
            master[ei] = germline[ei].clone();
        } else if event == EventKind::Both && germline[ei][0][3] > master[ei][0][3] {
            let top = germline[ei][0];
            let rest: Vec<_> = master[ei]
                .iter()
                .copied()
                .filter(|m| m[0] != top[0] && m[1] != top[1])
                .collect();
            master[ei] = std::iter::once(top).chain(rest).collect();
        }
    }
    let mut out = Vec::new();
    for ei in 0..gstat_rd.len() {
        if master[ei].is_empty() {
            continue;
        }
        let best = master[ei][0];
        let mut etype = "cnnloh";
        if best[0] > 2. {
            etype = "duplication";
        } else if best[0] < 2. {
            etype = "deletion";
        }
        let cnv = gstat_rd[ei] / fitm;
        let rd_pval = t_test_1_sample(fitm, gstat_rd[ei], gstat_error[ei], gstat_n[ei]);
        let pval = rd_pval * events[ei].baf_pval;
        let mut lh_del = 0.;
        let mut lh_loh = 0.;
        let mut lh_dup = 0.;
        for m in &master[ei] {
            if m[0] > 2. {
                lh_dup += m[3];
            } else if m[0] < 2. {
                lh_del += m[3];
            } else {
                lh_loh += m[3];
            }
        }
        let skip_baf = if phased {
            gstat_baf[ei].abs() == 0.
        } else {
            gstat_baf[ei] <= threshold
        };
        if skip_baf && cnv < 1.01 && cnv > 0.99 {
            continue;
        }
        if !phased && best[1] == 1. && best[2] == 1. {
            continue;
        }
        let models: Vec<[f64; 5]> = master[ei].iter().take(10).copied().collect();
        out.push(ScoredCall {
            etype,
            event: events[ei].clone(),
            cnv,
            pval,
            lh_del,
            lh_loh,
            lh_dup,
            bins: gstat_n[ei],
            models,
        });
        let _ = bin_size;
    }
    out
}

fn sort_by_lh_desc(rows: &mut [ModelRow]) {
    rows.sort_by(|a, b| b[3].partial_cmp(&a[3]).unwrap_or(std::cmp::Ordering::Equal));
}

impl SegmentEvent {
    pub fn baf_stats_unphased(lh: &[f64]) -> (f64, f64) {
        super::math::likelihood_baf_pval(lh)
    }

    pub fn baf_stats_phased(rc: (u64, u64)) -> (f64, f64) {
        rcounts_baf_pval(rc)
    }
}

impl Clone for SegmentEvent {
    fn clone(&self) -> Self {
        Self {
            chrom: self.chrom.clone(),
            start: self.start,
            end: self.end,
            size: self.size,
            baf: self.baf,
            baf_pval: self.baf_pval,
            q0: self.q0,
            p_n: self.p_n,
            p_ns: self.p_ns,
            p_p: self.p_p,
            hets: self.hets,
            homs: self.homs,
            segment: self.segment,
        }
    }
}
