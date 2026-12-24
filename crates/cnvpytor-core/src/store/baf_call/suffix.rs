//! HDF5 signal suffixes (`io.py` `suffix_*`).

use crate::genome::ChromosomeKind;

use super::super::snp::Selection;

pub fn snp_suffix(sel: Selection) -> String {
    let mut s = String::new();
    if sel.mask {
        s.push_str("_mask");
    }
    if sel.id {
        s.push_str("_id");
    }
    if sel.phase {
        s.push_str("_hap");
    }
    s
}

pub fn rd_suffix(use_gc: bool, rd_mask: bool) -> String {
    let mut s = String::new();
    if use_gc {
        s.push_str("_GC");
    }
    if rd_mask {
        s.push_str("_mask");
    }
    s
}

pub fn stat_suffix(kind: ChromosomeKind, use_gc: bool) -> String {
    let base = match kind {
        ChromosomeKind::Autosome | ChromosomeKind::Other => "_auto",
        ChromosomeKind::Sex => "_sex",
        ChromosomeKind::Mitochondrial => "_mt",
    };
    let mut s = base.to_string();
    if use_gc {
        s.push_str("_GC");
    }
    s
}
