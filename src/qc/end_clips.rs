//! `qc`: where do the clipped reads at each contig end go?
//!
//! For every contig end, the reads whose end-reaching alignment is clipped by
//! at least `--end-clip-min-len` bp are classified by where the clipped part of
//! the read continues: the **partner** is the read's alignment that covers the
//! clipped bases, i.e. the one adjacent in read coordinates in the direction of
//! the clip (`|gap or overlap| <= max(200 bp, 2 % of the read length)`, the
//! same tolerance as fish's hairpin/concatemer rule). It is evidence only (it
//! applies to linear and circular contigs alike) and never changes a tier.
//!
//! Input is the read-grouped alignment chains already built for the cross-contig
//! clip events ([`super::junctions::read_chains`]); there is no extra BAM pass.

use std::collections::BTreeMap;

use serde::Serialize;

use super::Region;
use super::circularity::Align;
use super::junctions::ChainEntry;

/// Floor of the adjacency tolerance in read coordinates (bp).
const ADJ_MIN: u64 = 200;

/// Counts for one contig end. `reads` is the sum of the five categories.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub struct EndClipCounts {
    pub reads: u64,
    /// Partner on this contig, same strand, reaching the opposite end.
    pub same_contig_other_end: u64,
    /// Partner elsewhere on this contig (anything else on it).
    pub same_contig: u64,
    /// Partner on another contig, per contig name.
    pub other_contig: BTreeMap<String, u64>,
    /// Partner on this contig, opposite strand, overlapping the end-read's
    /// alignment on the reference (fold-back).
    pub hairpin: u64,
    /// No adjacent partner alignment.
    pub nowhere: u64,
}

impl EndClipCounts {
    /// `other_contig` as `name:count` pairs joined by `,`, sorted by count
    /// descending then name; `.` when empty.
    pub fn other_contig_text(&self) -> String {
        if self.other_contig.is_empty() {
            return ".".to_string();
        }
        let mut v: Vec<(&String, &u64)> = self.other_contig.iter().collect();
        v.sort_by(|a, b| b.1.cmp(a.1).then(a.0.cmp(b.0)));
        v.iter().map(|(n, c)| format!("{n}:{c}")).collect::<Vec<_>>().join(",")
    }

    /// The BED `extra` column of the `end_clips` row.
    pub fn extra(&self) -> String {
        format!(
            "reads={};same_contig_other_end={};same_contig={};other_contig={};hairpin={};nowhere={}",
            self.reads,
            self.same_contig_other_end,
            self.same_contig,
            self.other_contig_text(),
            self.hairpin,
            self.nowhere
        )
    }
}

/// Start- and end-side counts of one contig.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub struct EndClips {
    pub start: EndClipCounts,
    pub end: EndClipCounts,
}

/// The two untiered `end_clips` BED rows of one contig: `[0, min(20, L))` for
/// the start and `[max(L - 20, 0), L)` for the end. Always produced (also with
/// zero reads).
pub(crate) fn end_clip_regions(tid: usize, len: u64, e: &EndClips) -> [Region; 2] {
    let row = |start: u64, end: u64, c: &EndClipCounts| Region {
        tid,
        start,
        end,
        label: "end_clips",
        score: 0,
        tier: "none",
        reason: ".".to_string(),
        depth_ratio: None,
        hiq_share: None,
        extra: c.extra(),
        lowcov: false,
        link: None,
        clip_left: None,
        clip_right: None,
    };
    [row(0, len.min(20), &e.start), row(len.saturating_sub(20), len, &e.end)]
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Side {
    Start,
    End,
}

/// The partner of alignment `i` of one read chain (sorted by query interval):
/// the alignment adjacent in read coordinates in the direction of the clip
/// (`next` = towards the read's 3' end). Only alignments with forward progress
/// in that direction count; the smallest `|gap|` wins, ties go to the lowest
/// chain index.
fn partner(chain: &[ChainEntry<'_>], i: usize, next: bool) -> Option<usize> {
    let a = chain[i].2;
    let (qs, qe) = a.q_span();
    let read_len = a.lead + a.aln + a.trail;
    let tol = ADJ_MIN.max(read_len / 50);
    let mut best: Option<(u64, usize)> = None;
    for (j, e) in chain.iter().enumerate() {
        if j == i {
            continue;
        }
        let (bs, be) = e.2.q_span();
        let (progress, gap) = if next { (bs > qs && be > qe, bs.abs_diff(qe)) } else { (bs < qs && be < qe, qs.abs_diff(be)) };
        if !progress || gap > tol {
            continue;
        }
        if best.is_none_or(|(g, _)| gap < g) {
            best = Some((gap, j));
        }
    }
    best.map(|(_, j)| j)
}

/// Classify the clipped reads at every contig end. `chains` comes from
/// [`super::junctions::read_chains`]; `names`/`lens` are indexed by contig id.
/// `tol` is `--circ-end-tol`, `min_len` is `--end-clip-min-len`. Each read is
/// counted once per contig end (its first qualifying alignment in chain order).
pub(crate) fn end_clips(
    chains: &[ChainEntry<'_>],
    names: &[String],
    lens: &[u64],
    tol: u64,
    min_len: u64,
) -> Vec<EndClips> {
    let mut out: Vec<EndClips> = (0..lens.len()).map(|_| EndClips::default()).collect();
    let mut i = 0;
    while i < chains.len() {
        let mut j = i;
        while j < chains.len() && chains[j].0 == chains[i].0 {
            j += 1;
        }
        let chain = &chains[i..j];
        // (contig, side) pairs already counted for this read.
        let mut seen: Vec<(u32, bool)> = Vec::new();
        for (k, &(_, tid, a)) in chain.iter().enumerate() {
            let len = lens[tid as usize];
            for side in [Side::End, Side::Start] {
                let (reaches, clip) = match side {
                    Side::End => (a.reaches_end(len, tol), a.trail),
                    Side::Start => (a.reaches_start(tol), a.lead),
                };
                if !reaches || clip < min_len {
                    continue;
                }
                let key = (tid, side == Side::End);
                if seen.contains(&key) {
                    continue;
                }
                seen.push(key);
                // The clip is after the aligned part in read order for a
                // forward end clip / reverse start clip, before it otherwise.
                let next = (side == Side::End) != a.rev;
                let counts = match side {
                    Side::End => &mut out[tid as usize].end,
                    Side::Start => &mut out[tid as usize].start,
                };
                counts.reads += 1;
                let Some(p) = partner(chain, k, next) else {
                    counts.nowhere += 1;
                    continue;
                };
                let (_, ptid, b) = chain[p];
                if ptid != tid {
                    *counts.other_contig.entry(names[ptid as usize].clone()).or_insert(0) += 1;
                } else if b.rev == a.rev
                    && match side {
                        Side::End => b.reaches_start(tol),
                        Side::Start => b.reaches_end(len, tol),
                    }
                {
                    counts.same_contig_other_end += 1;
                } else if b.rev != a.rev && overlaps(&a, &b) {
                    counts.hairpin += 1;
                } else {
                    counts.same_contig += 1;
                }
            }
        }
        i = j;
    }
    out
}

fn overlaps(a: &Align, b: &Align) -> bool {
    a.pos < b.ref_end && b.pos < a.ref_end
}

#[cfg(test)]
mod tests {
    #[test]
    fn end_clip_rows_on_short_contigs() {
        let e = super::EndClips::default();
        let r = super::end_clip_regions(0, 15, &e);
        assert_eq!((r[0].start, r[0].end, r[1].start, r[1].end), (0, 15, 0, 15));
        let r = super::end_clip_regions(0, 30, &e);
        assert_eq!((r[0].start, r[0].end, r[1].start, r[1].end), (0, 20, 10, 30));
        let r = super::end_clip_regions(0, 1000, &e);
        assert_eq!((r[0].start, r[0].end, r[1].start, r[1].end), (0, 20, 980, 1000));
        assert_eq!(r[0].extra, "reads=0;same_contig_other_end=0;same_contig=0;other_contig=.;hairpin=0;nowhere=0");
    }

    use super::*;
    use crate::qc::test_util::rec;

    const LEN: u64 = 10_000;

    /// Classify one read given as `(tid, Align)` alignments (any order).
    fn run_many(reads: &[(&str, Vec<(u32, Align)>)], min_len: u64) -> Vec<EndClips> {
        let names = vec!["A".to_string(), "B".to_string(), "C".to_string()];
        let lens = vec![LEN, LEN, LEN];
        let mut by: Vec<Vec<(Vec<u8>, Align)>> = vec![Vec::new(); 3];
        for (n, al) in reads {
            for (t, a) in al {
                by[*t as usize].push((n.as_bytes().to_vec(), *a));
            }
        }
        let chains = crate::qc::junctions::read_chains(&by);
        end_clips(&chains, &names, &lens, 50, min_len)
    }

    fn run(al: Vec<(u32, Align)>) -> Vec<EndClips> {
        run_many(&[("r", al)], 500)
    }

    /// Forward read: 2000 aligned bases at the contig end, 800 clipped after it;
    /// the clipped part continues at the contig start (a read of 2800 bases).
    fn fwd_end(tid: u32) -> (u32, Align) {
        (tid, rec(LEN - 2000, LEN, false, 0, 800, 2000))
    }

    #[test]
    fn same_contig_other_end_forward_and_reverse() {
        // Forward: end part [0,2000) then start part [2000,2800).
        let r = run(vec![fwd_end(0), (0, rec(0, 800, false, 2000, 0, 800))]);
        assert_eq!(r[0].end.reads, 1);
        assert_eq!(r[0].end.same_contig_other_end, 1, "{:?}", r[0]);
        // The start part's lead clip (2000) counts too: it precedes the start
        // part in the read and continues in the end part.
        assert_eq!(r[0].start.reads, 1);
        assert_eq!(r[0].start.same_contig_other_end, 1, "{:?}", r[0]);
        // Reverse strand: read orientation start part first.
        // read = [start part 800][end part 2000]; both stored reversed.
        let rv = run(vec![
            (0, rec(LEN - 2000, LEN, true, 0, 800, 2000)),
            (0, rec(0, 800, true, 2000, 0, 800)),
        ]);
        // End alignment: rev, trail 800 (ref orientation) = lead in read order,
        // so the partner is *before* it in the read: the start part [0,800).
        assert_eq!(rv[0].end.same_contig_other_end, 1, "{:?}", rv[0]);
        assert_eq!(rv[0].start.same_contig_other_end, 1, "{:?}", rv[0]);
    }

    #[test]
    fn hairpin_and_same_contig() {
        // Opposite strand, folds back over the same reference bases.
        let r = run(vec![fwd_end(0), (0, rec(LEN - 2000, LEN - 1200, true, 0, 2000, 800))]);
        assert_eq!(r[0].end.hairpin, 1, "{:?}", r[0]);
        // Same strand, interior of the contig: same_contig.
        let r = run(vec![fwd_end(0), (0, rec(3000, 3800, false, 2000, 0, 800))]);
        assert_eq!(r[0].end.same_contig, 1, "{:?}", r[0]);
        // Opposite strand but not overlapping: same_contig.
        let r = run(vec![fwd_end(0), (0, rec(3000, 3800, true, 0, 2000, 800))]);
        assert_eq!(r[0].end.same_contig, 1, "{:?}", r[0]);
        // Same strand reaching the *same* end is not other-end: same_contig.
        let r = run(vec![fwd_end(0), (0, rec(LEN - 900, LEN - 100, false, 2000, 0, 800))]);
        assert_eq!(r[0].end.same_contig, 1, "{:?}", r[0]);
    }

    #[test]
    fn other_contig_and_nowhere() {
        let r = run(vec![fwd_end(0), (1, rec(500, 1300, false, 2000, 0, 800))]);
        assert_eq!(r[0].end.other_contig.get("B"), Some(&1));
        assert_eq!(r[0].end.reads, 1);
        assert_eq!(r[1].start.reads, 0, "partner side is not an end read");
        let r = run(vec![fwd_end(0)]);
        assert_eq!((r[0].end.reads, r[0].end.nowhere), (1, 1));
    }

    #[test]
    fn direction_of_the_clip_matters() {
        // A forward end clip continues *after* the aligned part; an alignment
        // *before* it (the start part first in read order) is not the partner.
        let r = run(vec![
            (0, rec(LEN - 2000, LEN, false, 800, 0, 2000)), // trail 0: not clipped at the end
            (0, rec(0, 800, false, 0, 2000, 800)),
        ]);
        assert_eq!(r[0].end.reads, 0);
        // End clip 800 but the only other alignment lies before: nowhere.
        let r = run(vec![
            (0, rec(LEN - 2000, LEN, false, 800, 800, 2000)),
            (1, rec(0, 800, false, 0, 2800, 800)),
        ]);
        assert_eq!((r[0].end.reads, r[0].end.nowhere), (1, 1), "{:?}", r[0]);
        // Reverse read: the trail clip is *before* in read order, so a
        // following alignment is not the partner.
        let r = run(vec![
            (0, rec(LEN - 2000, LEN, true, 0, 800, 2000)),
            (1, rec(0, 800, true, 0, 2800, 800)),
        ]);
        // q_span(end) = (800, 2800); the other is (2800, 3600), after it, but
        // the clip is before the aligned part: nowhere.
        assert_eq!((r[0].end.reads, r[0].end.nowhere), (1, 1), "{:?}", r[0]);
    }

    #[test]
    fn gap_tolerance_and_threshold() {
        // Gap of exactly 200 is adjacent, 201 is not (read < 10 kb: 2 % < 200).
        let adj = |gap: u64| run(vec![fwd_end(0), (1, rec(0, 800, false, 2000 + gap, 0, 800))]);
        assert_eq!(adj(200)[0].end.other_contig.get("B"), Some(&1));
        assert_eq!(adj(201)[0].end.nowhere, 1);
        // Overlap of 200 bases is adjacent too.
        let r = run(vec![fwd_end(0), (1, rec(0, 800, false, 1800, 0, 800))]);
        assert_eq!(r[0].end.other_contig.get("B"), Some(&1));
        // Long read: 2 % of the read length raises the tolerance.
        let long = |gap: u64| {
            run(vec![
                (0, rec(LEN - 2000, LEN, false, 0, 20_000, 2000)),
                (1, rec(0, 20_000, false, 2000 + gap, 0, 20_000)),
            ])
        };
        let tol = 22_000 / 50; // read length 22 kb -> 440
        assert_eq!(long(tol)[0].end.other_contig.get("B"), Some(&1));
        assert_eq!(long(tol + 1)[0].end.nowhere, 1);
        // Clip threshold: 499 is not an end read, 500 is.
        let below = run_many(&[("r", vec![(0, rec(LEN - 2000, LEN, false, 0, 499, 2000))])], 500);
        assert_eq!(below[0].end.reads, 0);
        let at = run_many(&[("r", vec![(0, rec(LEN - 2000, LEN, false, 0, 500, 2000))])], 500);
        assert_eq!(at[0].end.reads, 1);
        // An alignment that stops short of the end by more than the tolerance
        // does not reach it.
        let short = run(vec![(0, rec(LEN - 2100, LEN - 100, false, 0, 800, 2000))]);
        assert_eq!(short[0].end.reads, 0);
    }

    #[test]
    fn counted_once_and_other_contig_text() {
        // Two reaching alignments of one read at the same end: one count.
        let r = run(vec![
            (0, rec(LEN - 2000, LEN, false, 0, 800, 2000)),
            (0, rec(LEN - 1000, LEN, false, 100, 900, 1000)),
        ]);
        assert_eq!(r[0].end.reads, 1);
        // other_contig: per-name counts, count desc then name; `.` when empty.
        let reads: Vec<(String, Vec<(u32, Align)>)> = [("r1", 2u32), ("r2", 1), ("r3", 1), ("r4", 2), ("r5", 1)]
            .iter()
            .map(|&(n, t)| (n.to_string(), vec![fwd_end(0), (t, rec(0, 800, false, 2000, 0, 800))]))
            .collect();
        let refs: Vec<(&str, Vec<(u32, Align)>)> = reads.iter().map(|(n, a)| (n.as_str(), a.clone())).collect();
        let r = run_many(&refs, 500);
        assert_eq!(r[0].end.reads, 5);
        assert_eq!(r[0].end.other_contig.get("B"), Some(&3));
        assert_eq!(r[0].end.other_contig.get("C"), Some(&2));
        assert_eq!(r[0].end.other_contig_text(), "B:3,C:2");
        let mut c = EndClipCounts::default();
        assert_eq!(c.other_contig_text(), ".");
        c.other_contig.insert("z".into(), 2);
        c.other_contig.insert("a".into(), 2);
        c.other_contig.insert("m".into(), 5);
        assert_eq!(c.other_contig_text(), "m:5,a:2,z:2");
        assert_eq!(
            EndClipCounts { reads: 3, nowhere: 3, ..Default::default() }.extra(),
            "reads=3;same_contig_other_end=0;same_contig=0;other_contig=.;hairpin=0;nowhere=3"
        );
    }
}
