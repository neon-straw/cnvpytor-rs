//! SNP options and their execution order in the pinned Python CLI.
use cnvpytor_core::{
    Result as CoreResult,
    store::{
        baf, baf_call, pileup,
        snp::{Context, Selection, VcfOptions},
        snp_rd, variants,
    },
};
use std::{iter::Peekable, path::PathBuf, str::FromStr};

#[derive(Debug, PartialEq)]
enum Caller {
    Baf(baf_call::Event),
    Combined(baf_call::Event),
    Subclones,
}

#[derive(Default)]
pub(super) struct Options {
    files: Vec<PathBuf>,
    somatic: Vec<PathBuf>,
    callset: Option<String>,
    stdin: bool,
    idvar: Option<PathBuf>,
    mask_file: Option<PathBuf>,
    mask_snps: bool,
    mask_snvs: Option<String>,
    sample: Option<String>,
    gt: Option<String>,
    ad: Option<String>,
    dp: Option<String>,
    no_counts: bool,
    no_filter: bool,
    pub(super) reference: Option<PathBuf>,
    pileup: Vec<PathBuf>,
    vcf_rd: Option<PathBuf>,
    snp_rd: bool,
    super_bin: Option<usize>,
    hist: Vec<i64>,
    bins: Vec<i64>,
    no_mask: bool,
    id: bool,
    phase: bool,
    hom: bool,
    reduce_noise: bool,
    alt: bool,
    no_likelihood: bool,
    resolution: Option<usize>,
    width: Option<f64>,
    min_count: Option<usize>,
    max_cn: Option<i64>,
    genome_norm_pct: Option<f64>,
    min_cell: Option<f64>,
    threshold: Option<f64>,
    overlap: Option<f64>,
    call_bins: Vec<i64>,
    caller: Option<Caller>,
}

pub(super) fn requested(option: &str) -> bool {
    matches!(
        option,
        "-vcf"
            | "-snp"
            | "--vcf"
            | "-somatic_snv"
            | "--somatic_snv"
            | "-stdin2snp"
            | "--stdin2snp"
            | "-idvar"
            | "--idvar"
            | "-mask"
            | "--mask"
            | "-mask_snps"
            | "--mask_snps"
            | "-mask_snvs"
            | "--mask_snvs"
            | "-pileup"
            | "--pileup_bam"
            | "-vcf2rd"
            | "--rd_from_vcf"
            | "-snp2rd"
            | "--rd_from_snp"
            | "-snp2his"
            | "--his_from_snp"
            | "-baf"
            | "--baf"
            | "-trio_phase"
            | "--trio_phase"
            | "-parents"
            | "--phase_parents"
    )
}

fn number<T: FromStr>(opt: &str, value: String, kind: &str) -> Result<T, String> {
    value
        .parse()
        .map_err(|_| format!("argument {opt}: invalid {kind} value: '{value}'"))
}

impl Options {
    pub(super) fn creates(&self) -> bool {
        !self.files.is_empty()
            || self.stdin
            || self.idvar.is_some()
            || !self.somatic.is_empty()
            || self.vcf_rd.is_some()
    }
    pub(super) fn before_trio(&self) -> bool {
        self.creates()
            || self.mask_file.is_some()
            || self.mask_snps
            || self.mask_snvs.is_some()
            || !self.pileup.is_empty()
            || self.snp_rd
    }

    pub(super) fn mutates(&self) -> bool {
        self.before_trio()
            || !self.hist.is_empty()
            || !self.bins.is_empty()
            || self.caller.is_some()
    }
    pub(super) fn selection(&self) -> Selection {
        Selection {
            mask: !self.no_mask,
            id: self.id,
            phase: self.phase,
        }
    }

    pub(super) fn parse(
        &mut self,
        opt: &str,
        attached: Option<String>,
        iter: &mut Peekable<impl Iterator<Item = String>>,
    ) -> Result<(), String> {
        let flag = match opt {
            "-stdin2snp" | "--stdin2snp" => Some(&mut self.stdin),
            "-noAD" | "--no_snp_counts" => Some(&mut self.no_counts),
            "-nofilter" | "--no_filter" => Some(&mut self.no_filter),
            "-snp2rd" | "--rd_from_snp" => Some(&mut self.snp_rd),
            "-mask_snps" | "--mask_snps" => Some(&mut self.mask_snps),
            "-nomask" | "--no_mask" => Some(&mut self.no_mask),
            "-useid" | "--use_id" => Some(&mut self.id),
            "-usephase" | "--use_phase" => Some(&mut self.phase),
            "-usehom" | "--use_hom" => Some(&mut self.hom),
            "-reducenoise" | "--reduce_noise" => Some(&mut self.reduce_noise),
            "-altc" | "--alt_corr" => Some(&mut self.alt),
            "-nolh" | "--no_save_likelihood" => Some(&mut self.no_likelihood),
            _ => None,
        };
        if let Some(flag) = flag {
            if let Some(v) = attached {
                return Err(format!("argument {opt}: ignored explicit argument '{v}'"));
            }
            *flag = true;
            return Ok(());
        }
        let list = match opt {
            "-vcf" | "-snp" | "--vcf" => Some(("-vcf/-snp/--vcf", &mut self.files)),
            "-somatic_snv" | "--somatic_snv" => {
                Some(("-somatic_snv/--somatic_snv", &mut self.somatic))
            }
            "-pileup" | "--pileup_bam" => Some(("-pileup/--pileup_bam", &mut self.pileup)),
            _ => None,
        };
        if let Some((name, paths)) = list {
            paths.clear();
            if let Some(v) = attached {
                paths.push(v.into());
            } else {
                while let Some(v) = iter.next_if(|s| !s.starts_with('-')) {
                    paths.push(v.into());
                }
            }
            if paths.is_empty() {
                return Err(format!("argument {name}: expected at least one argument"));
            }
            return Ok(());
        }
        if matches!(opt, "-baf" | "--baf" | "-snp2his" | "--his_from_snp") {
            let (name, bins) = if matches!(opt, "-baf" | "--baf") {
                ("-baf/--baf", &mut self.bins)
            } else {
                ("-snp2his/--his_from_snp", &mut self.hist)
            };
            bins.clear();
            if let Some(v) = attached {
                bins.push(super::size(&v, name)?);
            } else {
                while let Some(v) =
                    iter.next_if(|s| !s.starts_with('-') || s.parse::<i64>().is_ok())
                {
                    bins.push(super::size(&v, name)?);
                }
            }
            if bins.is_empty() {
                return Err(format!("argument {name}: expected at least one argument"));
            }
            return Ok(());
        }
        let value = || {
            attached
                .or_else(|| iter.next_if(|s| !s.starts_with('-') || s.parse::<f64>().is_ok()))
                .ok_or_else(|| format!("argument {opt}: expected one argument"))
        };
        match opt {
            "-sample" | "--vcf_sample" => self.sample = Some(value()?),
            "-ad" | "--ad_tag" => self.ad = Some(value()?),
            "-gt" | "--gt_tag" => self.gt = Some(value()?),
            "-dp" | "--dp_tag" => self.dp = Some(value()?),
            "-T" | "--reference_filename" => self.reference = Some(value()?.into()),
            "-callset" | "--callset" => self.callset = Some(value()?),
            "-idvar" | "--idvar" => self.idvar = Some(value()?.into()),
            "-mask" | "--mask" => self.mask_file = Some(value()?.into()),
            "-mask_snvs" | "--mask_snvs" => self.mask_snvs = Some(value()?),
            "-vcf2rd" | "--rd_from_vcf" => self.vcf_rd = Some(value()?.into()),
            "-sbin" | "--s_bin_size" => {
                self.super_bin = Some(super::size(&value()?, "-sbin/--s_bin_size")? as usize)
            }
            "-bafres" | "--baf_resolution" => {
                self.resolution = Some(number("-bafres/--baf_resolution", value()?, "int")?)
            }
            "-minc" | "--min_count" => {
                self.min_count = Some(number("-minc/--min_count", value()?, "int")?)
            }
            "-maxcn" | "--max_copy_number" => {
                self.max_cn = Some(number("-maxcn/--max_copy_number", value()?, "int")?)
            }
            "-blw" | "--baf_likelihood_width" => {
                self.width = Some(number("-blw/--baf_likelihood_width", value()?, "float")?)
            }
            "-mincf" | "--min_cell_fraction" => {
                self.min_cell = Some(number("-mincf/--min_cell_fraction", value()?, "float")?)
            }
            "-mindbaf" | "--baf_threshold" => {
                self.threshold = Some(number("-mindbaf/--baf_threshold", value()?, "float")?)
            }
            "-gnp" | "--genome_norm_pct" => {
                self.genome_norm_pct = Some(number("-gnp/--genome_norm_pct", value()?, "float")?)
            }
            "-oth" | "--overlap_threshold" => {
                self.overlap = Some(number("-oth/--overlap_threshold", value()?, "float")?)
            }
            _ => return Err(format!("unrecognized arguments: {opt}")),
        }
        Ok(())
    }

    pub(super) fn take_call(&mut self, values: &mut Vec<String>) -> Result<(), String> {
        let name = values.first().map(String::as_str);
        if !matches!(name, Some("baf" | "combined" | "subclones")) {
            return Ok(());
        }
        let (event, start) = match values.get(1).map(String::as_str) {
            _ if name == Some("subclones") => (baf_call::Event::Both, 1),
            Some("mosaic") => (baf_call::Event::Mosaic, 2),
            Some("germline") => (baf_call::Event::Germline, 2),
            Some(_) => (baf_call::Event::Both, 1),
            None => return Err("IndexError: list index out of range".into()),
        };
        self.caller = Some(match name {
            Some("combined") => Caller::Combined(event),
            Some("subclones") => Caller::Subclones,
            _ => Caller::Baf(event),
        });
        self.call_bins = super::deferred_bins(&values[start..], Some(super::Action::Call))?;
        values.clear();
        Ok(())
    }

    pub(super) fn import(&self, ctx: &Context<'_>, workers: usize) -> CoreResult<()> {
        let options = VcfOptions {
            sample: self.sample.as_deref().unwrap_or_default(),
            ad: self.ad.as_deref().unwrap_or("AD"),
            gt: self.gt.as_deref().unwrap_or("GT"),
            dp: self.dp.as_deref().unwrap_or("DP"),
            no_counts: self.no_counts,
            filter: !self.no_filter,
        };
        if !self.files.is_empty() {
            variants::import(ctx, &self.files, &options, None)?;
        }
        if self.stdin {
            variants::stdin(ctx, std::io::stdin().lock())?;
        }
        if let Some(path) = &self.idvar {
            variants::identify(ctx, path)?;
        }
        if !self.somatic.is_empty() {
            variants::import(
                ctx,
                &self.somatic,
                &options,
                Some(self.callset.as_deref().unwrap_or("default")),
            )?;
        }
        if let Some(path) = &self.vcf_rd {
            snp_rd::from_vcf(ctx, path, &options)?;
        }
        if !self.pileup.is_empty() {
            let pool = (workers > 1).then(super::super::pool_workers_reported);
            pileup::count_with_pool(ctx, &self.pileup, self.reference.as_deref(), pool)?;
        }
        if self.snp_rd {
            snp_rd::from_snp(ctx, self.selection(), self.super_bin.unwrap_or(10000))?;
        }
        if let Some(path) = &self.mask_file {
            variants::import_mask(ctx, path)?;
        }
        if self.mask_snps {
            variants::apply_mask(ctx, None)?;
        }
        if let Some(name) = &self.mask_snvs {
            variants::apply_mask(ctx, Some(name))?;
        }
        Ok(())
    }

    pub(super) fn histograms(&self, ctx: &Context<'_>, auto: bool, trim: bool) -> CoreResult<()> {
        if !self.hist.is_empty() {
            snp_rd::histograms(
                ctx,
                &self.hist,
                self.selection(),
                self.callset.as_deref(),
                self.min_count,
                auto,
                trim,
            )?;
        }
        if !self.bins.is_empty() {
            let opts = baf::Options {
                selection: self.selection(),
                resolution: self.resolution.unwrap_or(200),
                reduce_noise: self.reduce_noise,
                width: self.width.unwrap_or(0.8),
                use_hom: self.hom,
                alt_correct: self.alt,
                save_likelihood: !self.no_likelihood,
            };
            baf::calculate(ctx, &self.bins, &opts)?;
        }
        Ok(())
    }

    pub(super) fn call(
        &mut self,
        ctx: &Context<'_>,
        use_gc: bool,
        rd_mask: bool,
        rows: &mut Vec<String>,
    ) -> CoreResult<()> {
        if let Some(caller) = self.caller.take() {
            let event = match caller {
                Caller::Baf(event) | Caller::Combined(event) => event,
                Caller::Subclones => baf_call::Event::Both,
            };
            let opts = baf_call::Options {
                selection: self.selection(),
                event,
                use_gc,
                rd_mask,
                min_count: self.min_count,
                max_cn: self.max_cn.unwrap_or(10).max(0) as usize,
                negative_max_cn: self.max_cn.is_some_and(|v| v < 0),
                min_cell: self.min_cell.unwrap_or(0.),
                threshold: self.threshold.unwrap_or(0.),
                overlap: self.overlap,
                use_hom: self.hom,
            };
            match caller {
                Caller::Baf(_) => baf_call::call(ctx, &self.call_bins, &opts, rows)?,
                Caller::Combined(_) => baf_call::combined::call(
                    ctx,
                    &self.call_bins,
                    &opts,
                    self.genome_norm_pct,
                    rows,
                )?,
                Caller::Subclones => baf_call::subclones::call(ctx, &self.call_bins, &opts, rows)?,
            }
        }
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_snp_pipeline() {
        let args:Vec<_> = "-root a.pytor -vcf in.vcf in2.vcf -sample=S1 -gt GT2 -noAD -pileup a.bam b.bam -nomask -useid -usephase -baf 100 1000 -call baf mosaic 1000".split_whitespace().map(std::ffi::OsString::from).collect();
        assert!(super::super::requested(&args));
        let mut cmd = super::super::parse(&args).unwrap();
        assert_eq!(cmd.snp.files.len(), 2);
        assert_eq!(cmd.snp.pileup.len(), 2);
        assert_eq!(cmd.snp.sample.as_deref(), Some("S1"));
        assert!(cmd.snp.no_counts && !cmd.snp.selection().mask);
        assert!(cmd.snp.selection().id && cmd.snp.selection().phase);
        assert_eq!(cmd.snp.bins, [100, 1000]);
        assert!(cmd.snp.take_call(&mut cmd.calls).is_ok());
        assert!(matches!(
            cmd.snp.caller,
            Some(Caller::Baf(baf_call::Event::Mosaic))
        ));
        assert_eq!(cmd.snp.call_bins, [1000]);
        assert!(cmd.calls.is_empty());
    }

    #[test]
    fn joint_modes_keep_order_and_use_last_call() {
        let args: Vec<_> = "-root a.pytor -call baf 100 --genome_norm_pct 0.65 -call combined germline 500 100 500"
            .split_whitespace().map(std::ffi::OsString::from).collect();
        let mut cmd = super::super::parse(&args).unwrap();
        cmd.snp.take_call(&mut cmd.calls).unwrap();
        assert_eq!(
            cmd.snp.caller,
            Some(Caller::Combined(baf_call::Event::Germline))
        );
        assert_eq!(cmd.snp.genome_norm_pct, Some(0.65));
        assert_eq!(cmd.snp.call_bins, [500, 100, 500]);
        let mut values = vec!["subclones".to_owned()];
        cmd.snp.take_call(&mut values).unwrap();
        assert_eq!(cmd.snp.caller, Some(Caller::Subclones));
        assert!(cmd.snp.call_bins.is_empty());
    }

    #[test]
    fn reject_missing_or_invalid_arguments() {
        for bad in [
            "-vcf -nomask",
            "-baf 150",
            "-snp2his -10",
            "-bafres bad",
            "-sbin",
            "-nomask=0",
        ] {
            let args: Vec<_> = format!("-root a.pytor {bad}")
                .split_whitespace()
                .map(std::ffi::OsString::from)
                .collect();
            assert!(super::super::parse(&args).is_err(), "{bad}");
        }
    }

    #[test]
    fn preserve_rd_and_genotype_defaults() {
        let args: Vec<_> = "-root a.pytor -genotype 100 -a"
            .split_whitespace()
            .map(std::ffi::OsString::from)
            .collect();
        let cmd = super::super::parse(&args).unwrap();
        assert!(!cmd.snp.mutates());
        assert!(cmd.snp.selection().mask && !cmd.mask);
    }
}
