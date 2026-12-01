//! How feature locations move when bases are inserted or deleted.
//!
//! Locations use gb-io's `Location` type (the GenBank location grammar as a tree:
//! `complement(join(1..10,20..30))` = Complement(Join([Range, Range]))).
//! Coordinates are 0-based, end-exclusive: GenBank `1..10` is `Range(0, 10)`.
//!
//! Rules (same behaviour as .dna files):
//! - insert strictly inside a range      -> the range grows
//! - insert at or before a range's start -> the range moves right
//! - insert at or after a range's end    -> the range is unchanged
//! - delete overlapping a range          -> the range is trimmed; fully deleted -> removed
//! - a feature whose every part was deleted -> the whole feature is removed (`None`)

use gb_io::seq::{After, Before, Location};

/// New location after inserting `n` bases at position `pos`.
///
/// `match` is Rust's switch statement on steroids: each arm unpacks one variant of the
/// `Location` enum and binds its inner values to names (`s`, `e`, `before`, ...).
pub fn after_insert(loc: &Location, pos: i64, n: i64) -> Location {
    // Small helper closure: a point at or after `pos` moves right by `n`.
    let point = |x: i64| if x >= pos { x + n } else { x };
    match loc {
        Location::Range((s, before), (e, after)) => {
            let (s, e) = (*s, *e); // `*` copies the numbers out of the borrowed tuple
            let (s2, e2) = if pos <= s {
                (s + n, e + n) // insertion before (or at) the start: shift
            } else if pos < e {
                (s, e + n) // insertion strictly inside: grow
            } else {
                (s, e) // insertion after: untouched
            };
            // `.clone()` copies the small Before/After flags (the "<" / ">" fuzzy markers).
            Location::Range((s2, before.clone()), (e2, after.clone()))
        }
        Location::Between(a, b) => Location::Between(point(*a), point(*b)),
        Location::Complement(inner) => Location::Complement(Box::new(after_insert(inner, pos, n))),
        // `.iter().map(...).collect()` builds a new Vec from the transformed children.
        Location::Join(v) => Location::Join(v.iter().map(|l| after_insert(l, pos, n)).collect()),
        Location::Order(v) => Location::Order(v.iter().map(|l| after_insert(l, pos, n)).collect()),
        Location::Bond(v) => Location::Bond(v.iter().map(|l| after_insert(l, pos, n)).collect()),
        Location::OneOf(v) => Location::OneOf(v.iter().map(|l| after_insert(l, pos, n)).collect()),
        // Text with ambiguous ends: every number moves like a point. Another record's part and gaps have no position here.
        Location::External(text, None) if !fuzzy_numbers(text).is_empty() => Location::External(map_fuzzy(text, point), None),
        Location::External(..) | Location::Gap(_) => loc.clone(),
    }
}

/// New location after deleting bases `[start, end)`, or `None` if nothing is left.
///
/// `Option<Location>` is how Rust says "maybe a location": `Some(loc)` or `None`.
pub fn after_delete(loc: &Location, start: i64, end: i64) -> Option<Location> {
    let len = end - start;
    // Where a coordinate lands after the deletion: before it -> same; after it -> shifted
    // left; inside it -> collapses onto `start`.
    let point = |x: i64| {
        if x <= start {
            x
        } else if x >= end {
            x - len
        } else {
            start
        }
    };
    // Shared logic for the list variants: transform each child, drop deleted ones.
    // `filter_map` = map + drop the `None`s in one pass.
    let children = |v: &Vec<Location>| -> Vec<Location> {
        v.iter().filter_map(|l| after_delete(l, start, end)).collect()
    };
    match loc {
        Location::Range((s, before), (e, after)) => {
            let (s2, e2) = (point(*s), point(*e));
            if s2 >= e2 {
                None // the whole range was inside the deletion
            } else {
                Some(Location::Range((s2, before.clone()), (e2, after.clone())))
            }
        }
        Location::Between(a, b) => Some(Location::Between(point(*a), point(*b))),
        // `?` on an Option: if the inner location vanished, the complement vanishes too.
        Location::Complement(inner) => Some(Location::Complement(Box::new(after_delete(inner, start, end)?))),
        Location::Join(v) => collapse(children(v), Location::Join),
        Location::Order(v) => collapse(children(v), Location::Order),
        Location::Bond(v) => non_empty(children(v)).map(Location::Bond),
        Location::OneOf(v) => non_empty(children(v)).map(Location::OneOf),
        Location::External(text, None) if !fuzzy_numbers(text).is_empty() => {
            let numbers = fuzzy_numbers(text);
            let (lo, hi) = (numbers.iter().min().unwrap() - 1, *numbers.iter().max().unwrap());
            if point(lo) >= point(hi) { None } else { Some(Location::External(map_fuzzy(text, point), None)) }
        }
        Location::External(..) | Location::Gap(_) => Some(loc.clone()),
    }
}

/// A join with no parts left disappears; a join with a single part becomes that part
/// (GenBank `join(5..10)` is legal but ugly).
///
/// `wrap: fn(Vec<Location>) -> Location` = we pass the enum variant itself as a function,
/// e.g. `Location::Join`, so the same code serves Join and Order.
fn collapse(mut parts: Vec<Location>, wrap: fn(Vec<Location>) -> Location) -> Option<Location> {
    match parts.len() {
        0 => None,
        1 => parts.pop(),
        _ => Some(wrap(parts)),
    }
}

fn non_empty(parts: Vec<Location>) -> Option<Vec<Location>> {
    if parts.is_empty() { None } else { Some(parts) }
}

/// The part of `loc` inside a window of `len` bases that starts at `start` on a circle of
/// `n` bases (the window may pass the origin: `start + len > n`), as a location relative
/// to the window start; `None` when nothing of it is inside. This is what Copy across the
/// origin and Rotate use.
///
/// Each part of a join is cut and moved on its own, so the parts stay in their original
/// order (a feature's own sequence is read part after part). A part that straddles the
/// cut splits into two parts, the piece before the cut first. Neighbouring parts that
/// end up touching are merged (`join(1..5,6..10)` reads the same as `1..10`).
pub fn clip_window(loc: &Location, start: i64, len: i64, n: i64) -> Option<Location> {
    let w = Window { start, end: start + len, n };
    let parts = w.parts(loc);
    if parts.is_empty() {
        return None;
    }
    Some(merged(parts, if matches!(loc, Location::Order(_)) { Location::Order } else { Location::Join }))
}

/// The window of `clip_window`: bases `[start, end)` of the circle unrolled (end <= start + n).
struct Window {
    start: i64,
    end: i64,
    n: i64,
}

impl Window {
    /// A range `[s, e)` as 0-2 pieces `(new start, new end, start was cut, end was cut)`:
    /// first the bases before `end - n` (they come after the origin, so they land at the end
    /// of the window), then the bases from `start` up (they land at its start). That is
    /// also the order along the range, so a range keeps reading in the same direction.
    fn pieces(&self, s: i64, e: i64) -> Vec<(i64, i64, bool, bool)> {
        let mut out = Vec::new();
        if self.end > self.n {
            let hi = e.min(self.end - self.n);
            if s < hi {
                out.push((s + self.n - self.start, hi + self.n - self.start, false, hi != e));
            }
        }
        let (lo, hi) = (s.max(self.start), e.min(self.end.min(self.n)));
        if lo < hi {
            out.push((lo - self.start, hi - self.start, lo != s, hi != e));
        }
        out
    }

    /// The flat list of pieces of `loc`, in order.
    fn parts(&self, loc: &Location) -> Vec<Location> {
        match loc {
            Location::Range((s, before), (e, after)) => self
                .pieces(*s, *e)
                .into_iter()
                // A "<" / ">" marker stays only on an end that was not cut.
                .map(|(a, b, cut_a, cut_b)| {
                    Location::Range((a, Before(before.0 && !cut_a)), (b, After(after.0 && !cut_b)))
                })
                .collect(),
            Location::Between(a, b) => {
                let inside = *a >= self.start && *a <= self.end.min(self.n);
                let after_origin = self.end > self.n && *a < self.end - self.n;
                if after_origin {
                    vec![Location::Between(a + self.n - self.start, b + self.n - self.start)]
                } else if inside {
                    vec![Location::Between(a - self.start, b - self.start)]
                } else {
                    Vec::new()
                }
            }
            Location::Complement(inner) => {
                let parts = self.parts(inner);
                if parts.is_empty() {
                    return parts;
                }
                // Same order inside as before: the complement reads the whole run backwards.
                vec![Location::Complement(Box::new(merged(parts, Location::Join)))]
            }
            Location::Join(v) | Location::Order(v) => v.iter().flat_map(|l| self.parts(l)).collect(),
            Location::Bond(v) => non_empty(v.iter().flat_map(|l| self.parts(l)).collect()).map(Location::Bond).into_iter().collect(),
            Location::OneOf(v) => non_empty(v.iter().flat_map(|l| self.parts(l)).collect()).map(Location::OneOf).into_iter().collect(),
            Location::External(..) | Location::Gap(_) => vec![loc.clone()],
        }
    }
}

/// `parts` as one location: touching neighbours merged, a single part as itself, else `wrap`.
fn merged(parts: Vec<Location>, wrap: fn(Vec<Location>) -> Location) -> Location {
    let mut out: Vec<Location> = Vec::new();
    for p in parts {
        // Merge only two plain ranges where the first ends exactly where the next starts.
        let touching = match (out.last(), &p) {
            (Some(Location::Range(_, (end, _))), Location::Range((s, _), _)) => end == s,
            _ => false,
        };
        if touching {
            if let (Some(Location::Range(from, _)), Location::Range(_, to)) = (out.pop(), p) {
                out.push(Location::Range(from, to));
            }
        } else {
            out.push(p);
        }
    }
    if out.len() == 1 { out.pop().unwrap() } else { wrap(out) }
}

/// `after_insert` for `n` bases typed at the origin of a feature that runs through it (`at` is 0, or the length of the
/// sequence for bases typed after its last base): the part that starts at base 1 (or ends at the last base) grows
/// instead of the other part moving away, so the new bases are inside the feature with no hole.
pub fn after_insert_at_origin(loc: &Location, n: i64, at: i64) -> Location {
    match loc {
        Location::Range((0, before), (e, after)) if at == 0 => Location::Range((0, before.clone()), (e + n, after.clone())),
        Location::Range((s, before), (e, after)) if at > 0 && *e == at => Location::Range((*s, before.clone()), (e + n, after.clone())),
        Location::Complement(inner) => Location::Complement(Box::new(after_insert_at_origin(inner, n, at))),
        Location::Join(v) => Location::Join(v.iter().map(|l| after_insert_at_origin(l, n, at)).collect()),
        Location::Order(v) => Location::Order(v.iter().map(|l| after_insert_at_origin(l, n, at)).collect()),
        other => after_insert(other, at, n),
    }
}

/// True when the parts of `spans` (0-based, as `spans` gives them) run through the origin of a circle of `len` bases:
/// one part ends at `len` and a different one starts at 0.
pub fn through_origin(spans: &[(i64, i64)], len: i64) -> bool {
    spans.len() > 1 && spans.iter().any(|&(_, b)| b == len) && spans.iter().any(|&(a, _)| a == 0)
}

/// The parts of a feature on a circle of `n` bases in UNWRAPPED coordinates: a part that starts before the one
/// before it has gone past the origin, so it and the parts after it move up by `n`; parts that then touch merge. So
/// `join(4800..4862,1..20)` on 4862 bases is `[(4799, 4882)]`. A position is read modulo `n`. Parts stay in increasing
/// order and only the tail passes `n`. This is the ONE way the program holds a feature across the origin
/// (the GenBank `join(...)` is only the file's way of writing it).
pub fn unwrap_spans(spans: &[(i64, i64)], n: i64) -> Vec<(i64, i64)> {
    let mut out: Vec<(i64, i64)> = Vec::with_capacity(spans.len());
    let mut shift = 0;
    let mut last_start = i64::MIN;
    for &(a, b) in spans {
        if a < last_start && n > 0 {
            shift += n; // went round the origin
        }
        last_start = a;
        let (a, b) = (a + shift, b + shift);
        match out.last_mut() {
            Some(prev) if prev.1 == a => prev.1 = b,
            _ => out.push((a, b)),
        }
    }
    out
}

/// The numbers of a location kept as text (`(10.20)..30`, `10..(20.30)`), 1-based, in that order; empty when `text`
/// holds anything else (a remote accession, a word).
fn fuzzy_numbers(text: &str) -> Vec<i64> {
    let bare = text.replace("join", "").replace("order", "").replace("complement", "");
    if !bare.chars().all(|c| c.is_ascii_digit() || "().<>^,".contains(c)) {
        return Vec::new();
    }
    text.split(|c: char| !c.is_ascii_digit()).filter_map(|t| t.parse().ok()).collect()
}

/// `text` with every number mapped through `f` (a 0-based position of the number's base, the new one).
fn map_fuzzy(text: &str, f: impl Fn(i64) -> i64) -> String {
    let mut out = String::new();
    let mut digits = String::new();
    for c in text.chars().chain(std::iter::once(' ')) {
        if c.is_ascii_digit() {
            digits.push(c);
            continue;
        }
        if !digits.is_empty() {
            out += &(f(digits.parse::<i64>().unwrap() - 1) + 1).to_string();
            digits.clear();
        }
        out.push(c);
    }
    out.pop();
    out
}

/// Flatten a location into its base ranges, in order, plus the strand
/// (+1 forward, -1 reverse). Used for drawing and overlap queries.
///
/// A location the reader keeps as text with ambiguous ends (`(10.20)..30`, `10..(20.30)`) has the WIDEST extent
/// those numbers allow (10..30) as its one range; a part on another record has none.
pub fn spans(loc: &Location) -> (Vec<(i64, i64)>, i8) {
    let mut out = Vec::new();
    let mut strand = 1;
    collect(loc, false, &mut out, &mut strand);
    (out, strand)
}

// `&mut Vec<...>` lets the recursive calls append to one shared output list.
fn collect(loc: &Location, reverse: bool, out: &mut Vec<(i64, i64)>, strand: &mut i8) {
    match loc {
        Location::Range((s, _), (e, _)) => {
            out.push((*s, *e));
            if reverse {
                *strand = -1;
            }
        }
        // `20^21` is the gap between bases 20 and 21: at 0-based position 20, where the second base starts.
        Location::Between(_, b) => out.push((*b, *b)),
        Location::Complement(inner) => collect(inner, !reverse, out, strand),
        // `join(complement(30..40),complement(10..20))` lists its parts in READING order (a minus-strand feature read from its
        // high end): its spans are those of `complement(join(10..20,30..40))`, so every reader sees ONE order (lowest first).
        Location::Join(v) if !v.is_empty() && v.iter().all(|l| matches!(l, Location::Complement(_))) => {
            for l in v.iter().rev() {
                collect(l, reverse, out, strand);
            }
        }
        Location::Join(v) | Location::Order(v) | Location::Bond(v) | Location::OneOf(v) => {
            for l in v {
                collect(l, reverse, out, strand);
            }
        }
        Location::External(text, None) => {
            let numbers = fuzzy_numbers(text);
            if let (Some(lo), Some(hi)) = (numbers.iter().min(), numbers.iter().max()) {
                out.push((lo - 1, *hi));
                if reverse != text.contains("complement") {
                    *strand = -1;
                }
            }
        }
        Location::External(..) | Location::Gap(_) => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn r(s: i64, e: i64) -> Location {
        Location::simple_range(s, e)
    }

    #[test]
    fn delete_rules() {
        assert_eq!(after_delete(&r(10, 20), 0, 5), Some(r(5, 15))); // before: shift
        assert_eq!(after_delete(&r(10, 20), 5, 15), Some(r(5, 10))); // overlaps start: trim
        assert_eq!(after_delete(&r(10, 20), 12, 14), Some(r(10, 18))); // inside: shrink
        assert_eq!(after_delete(&r(10, 20), 10, 20), None); // exactly covered: removed
        // complement(join(a,b)) losing one part collapses to complement(b)
        let cj = Location::Complement(Box::new(Location::Join(vec![r(0, 5), r(10, 20)])));
        assert_eq!(
            after_delete(&cj, 0, 5),
            Some(Location::Complement(Box::new(r(5, 15))))
        );
    }

    #[test]
    fn spans_and_strand() {
        let cj = Location::Complement(Box::new(Location::Join(vec![r(0, 5), r(10, 20)])));
        assert_eq!(spans(&cj), (vec![(0, 5), (10, 20)], -1));
        assert_eq!(spans(&r(3, 4)), (vec![(3, 4)], 1));
        // parts written in reading order (each complement(...)) list as complement(join(...)) does: lowest first
        let reading = Location::from_gb_format("join(complement(3000..3100),complement(2000..2100))").unwrap();
        let usual = Location::from_gb_format("complement(join(2000..2100,3000..3100))").unwrap();
        assert_eq!(spans(&reading), (vec![(1999, 2100), (2999, 3100)], -1));
        assert_eq!(spans(&reading), spans(&usual));
        // a real wrap on the minus strand, in reading order, is still one that crosses the origin
        let wrap = Location::from_gb_format("join(complement(1..20),complement(4800..4862))").unwrap();
        assert_eq!(unwrap_spans(&spans(&wrap).0, 4862), vec![(4799, 4882)]);
        assert_eq!(unwrap_spans(&spans(&reading).0, 5000), vec![(1999, 2100), (2999, 3100)]);
    }

    #[test]
    fn unwrapped_spans_and_ambiguous_locations() {
        assert_eq!(unwrap_spans(&[(4799, 4862), (0, 20)], 4862), vec![(4799, 4882)]);
        assert_eq!(unwrap_spans(&[(4799, 4850), (0, 20)], 4862), vec![(4799, 4850), (4862, 4882)]);
        assert_eq!(unwrap_spans(&[(1, 5), (10, 20)], 4862), vec![(1, 5), (10, 20)]);
        assert!(through_origin(&[(93, 100), (0, 10)], 100) && !through_origin(&[(0, 100)], 100));
        // `(10.20)..30` has its widest extent 10..30; edits move its numbers
        let fuzzy = Location::from_gb_format("(10.20)..30").unwrap();
        assert_eq!(spans(&fuzzy).0, vec![(9, 30)]);
        assert_eq!(spans(&after_insert(&fuzzy, 0, 5)).0, vec![(14, 35)]);
        assert_eq!(spans(&after_delete(&fuzzy, 0, 5).unwrap()).0, vec![(4, 25)]);
        assert_eq!(after_delete(&fuzzy, 0, 40), None);
        assert_eq!(after_insert(&fuzzy, 0, 5).to_gb_format(), "(15.25)..35");
        // inside a join, and complement(...) of one, the same
        let j = Location::from_gb_format("complement(join(1..5,(10.20)..(30.40)))").unwrap();
        assert_eq!(spans(&j), (vec![(0, 40)], -1));
        // another record has no extent here
        assert!(spans(&Location::from_gb_format("J00194.1:100..202").unwrap()).0.is_empty());
    }

    #[test]
    fn clip_window_keeps_parts_in_reading_order() {
        // join(191..200,1..10) on a 200-base circle, cut so the window starts at base 6:
        // old 190..199 -> 185..194 then old 0..4 -> 195..199 (touching: merged), then
        // old 5..9 -> 0..4. The old code put 0..4 before 195..199, scrambling the feature.
        let j = Location::Join(vec![r(190, 200), r(0, 10)]);
        let got = clip_window(&j, 5, 200, 200).unwrap();
        assert_eq!(spans(&got).0, vec![(185, 200), (0, 5)]);
        // A window that does not cut anything: just a shift.
        assert_eq!(clip_window(&r(10, 20), 5, 50, 200), Some(r(5, 15)));
        // Outside the window: gone. Partly inside: clipped.
        assert_eq!(clip_window(&r(100, 120), 5, 50, 200), None);
        assert_eq!(clip_window(&r(0, 20), 10, 50, 200), Some(r(0, 10)));
        // A complement keeps its strand and its parts' order.
        let c = Location::Complement(Box::new(Location::Join(vec![r(17, 20), r(0, 3)])));
        let got = clip_window(&c, 15, 10, 20).unwrap();
        assert_eq!(spans(&got), (vec![(2, 8)], -1));
        // A range split by the window start becomes two parts, the lower bases first.
        let got = clip_window(&r(8, 14), 10, 20, 20).unwrap();
        assert_eq!(spans(&got).0, vec![(18, 20), (0, 4)]);
        let got = clip_window(&r(8, 14), 12, 20, 20).unwrap();
        assert_eq!(spans(&got).0, vec![(16, 20), (0, 2)]);
    }
}
