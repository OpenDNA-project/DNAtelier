//! How feature locations are held, and how they move when bases are inserted or deleted.
//!
//! Locations use gb-io's `Location` type (the GenBank location grammar as a tree:
//! `complement(join(1..10,20..30))` = Complement(Join([Range, Range]))).
//! Coordinates are 0-based, end-exclusive: GenBank `1..10` is `Range(0, 10)`.
//!
//! ONE way to hold a feature across the origin of a circular sequence of `n` bases: UNWRAPPED. In memory it is one range whose end
//! passes `n` (`join(4800..4862,1..20)` on 4862 bases is `Range(4799, 4882)`, `complement(join(4800..4862,1..20))` is its complement);
//! a position is always read modulo `n`. A feature of several parts (exons) keeps them in increasing unwrapped order and only the tail
//! may pass `n` (`join(4800..4850,1..20)` is `Join[(4799,4850),(4862,4882)]`). `wrap_in` turns the GenBank text (what a file or Python
//! gives) into this form, `unwrap_out` splits it back into the usual `join(...)` for a file; both leave alone what they do not understand
//! (a location kept as text, a remote part, a bond), so it round-trips unchanged. A linear sequence (`n` = 0) never has either.
//!
//! The edit rules (a point at the origin is `pos` and also `pos + n`, `pos + 2n`...: the circle is the line repeated):
//! - insert strictly inside a range      -> the range grows
//! - insert at or before a range's start -> the range moves right
//! - insert at or after a range's end    -> the range is unchanged
//! - delete overlapping a range          -> the range is trimmed; fully deleted -> removed
//! - a feature whose every part was deleted -> the whole feature is removed (`None`)

use gb_io::seq::{After, Before, Location};

/// One point of an insertion: new location after inserting `n` bases at `pos` on the (unwrapped) line.
///
/// `match` is Rust's switch statement on steroids: each arm unpacks one variant of the
/// `Location` enum and binds its inner values to names (`s`, `e`, `before`, ...).
fn insert_at(loc: &Location, pos: i64, n: i64) -> Location {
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
        Location::Complement(inner) => Location::Complement(Box::new(insert_at(inner, pos, n))),
        // `.iter().map(...).collect()` builds a new Vec from the transformed children.
        Location::Join(v) => Location::Join(v.iter().map(|l| insert_at(l, pos, n)).collect()),
        Location::Order(v) => Location::Order(v.iter().map(|l| insert_at(l, pos, n)).collect()),
        Location::Bond(v) => Location::Bond(v.iter().map(|l| insert_at(l, pos, n)).collect()),
        Location::OneOf(v) => Location::OneOf(v.iter().map(|l| insert_at(l, pos, n)).collect()),
        // Text with ambiguous ends: every number moves like a point. Another record's part and gaps have no position here.
        Location::External(text, None) if !fuzzy_numbers(text).is_empty() => Location::External(map_fuzzy(text, point), None),
        Location::External(..) | Location::Gap(_) => loc.clone(),
    }
}

/// New location after inserting `ins` bases at `pos` of a sequence of `n` bases (`n` = 0: a linear sequence).
///
/// On a circle the insertion also happens at `pos + n`, `pos + n + ins`... (the line repeated, each lap one turn longer than
/// the one before), as far as the feature reaches. That is all it takes for the two cases that used to be special: bases typed at
/// the origin of a feature that runs through it go INTO the feature (the part after the origin grows, no hole), and bases
/// typed at the end of the sequence grow the part before it. That holds for bases typed (`typed`); bases that replace others
/// are not typed in: at the origin they stay out of a feature through it, which is then in two parts with the new bases between.
pub fn after_insert(loc: &Location, pos: i64, ins: i64, n: i64, typed: bool) -> Location {
    if let Some((k, minus)) = site_of(loc, n) {
        // a site between two bases is one boundary: an insertion before it moves it, at it or after it leaves it; the origin of a circle stays
        let moved = if n > 0 && k == n { n + ins } else if pos < k { k + ins } else { k };
        return site_at(moved, minus, if n > 0 { n + ins } else { 0 }).unwrap_or_else(|| loc.clone());
    }
    let loc = if n > 0 && !typed && (pos == 0 || pos == n) { &split_at_origin(loc, n) } else { loc };
    let mut out = insert_at(loc, pos, ins);
    if n > 0 {
        let mut k = 1;
        while max_end(&out) > pos + k * (n + ins) {
            out = insert_at(&out, pos + k * (n + ins), ins);
            k += 1;
        }
        out = normalize(out, n + ins);
    }
    out
}

/// `loc` with every range that goes through the origin (starts before `n`, ends after it) cut into its two parts there.
fn split_at_origin(loc: &Location, n: i64) -> Location {
    let cut = |l: &Location| -> Vec<Location> {
        match l {
            Location::Range((s, b), (e, a)) if *s < n && *e > n => {
                vec![Location::Range((*s, b.clone()), (n, After(false))), Location::Range((n, Before(false)), (*e, a.clone()))]
            }
            Location::Range(..) => vec![l.clone()],
            other => vec![split_at_origin(other, n)],
        }
    };
    match loc {
        Location::Range(..) => {
            let mut parts = cut(loc);
            if parts.len() == 1 { parts.pop().unwrap() } else { Location::Join(parts) }
        }
        Location::Complement(inner) => Location::Complement(Box::new(split_at_origin(inner, n))),
        Location::Join(v) => Location::Join(v.iter().flat_map(cut).collect()),
        Location::Order(v) => Location::Order(v.iter().flat_map(cut).collect()),
        other => other.clone(),
    }
}

/// One point of a deletion: the location after deleting bases `[start, end)` of the (unwrapped) line, or `None` if nothing is left.
///
/// `Option<Location>` is how Rust says "maybe a location": `Some(loc)` or `None`.
fn delete_at(loc: &Location, start: i64, end: i64) -> Option<Location> {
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
    let children = |v: &Vec<Location>| -> Vec<Location> { v.iter().filter_map(|l| delete_at(l, start, end)).collect() };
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
        Location::Complement(inner) => Some(Location::Complement(Box::new(delete_at(inner, start, end)?))),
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

/// New location after deleting bases `[start, end)` of a sequence of `n` bases (`n` = 0: linear), or `None` if nothing is left.
/// On a circle the same bases are deleted from every lap the feature reaches (the second lap is `n - (end - start)` further on).
pub fn after_delete(loc: &Location, start: i64, end: i64, n: i64) -> Option<Location> {
    if let Some((k, minus)) = site_of(loc, n) {
        // a site between two bases is one boundary: before the deletion it stays, after it shifts, inside it (both neighbours gone) it is
        // where they were; the origin of a circle stays the origin. On a line a site can end up before the first base (`0^1`).
        let len = end - start;
        let n2 = if n > 0 { n - len } else { 0 };
        if n > 0 && n2 <= 0 {
            return None;
        }
        let moved = if n > 0 && k == n { n2 } else if k <= start { k } else if k >= end { k - len } else { start };
        return site_at(moved, minus, n2);
    }
    let mut out = delete_at(loc, start, end)?;
    let n2 = n - (end - start);
    if n > 0 && n2 > 0 {
        let mut k = 1;
        while max_end(&out) > start + k * n2 {
            out = delete_at(&out, start + k * n2, end + k * n2)?;
            k += 1;
        }
        out = normalize(out, n2);
    }
    Some(out)
}

/// `loc` as a site between two bases: (its boundary `k`, on the other strand?) for `k^k+1` and `complement(k^k+1)`. `n` is the length of a
/// circle (0 for a line); the origin of a circle, `n^1`, is the boundary `n`.
fn site_of(loc: &Location, n: i64) -> Option<(i64, bool)> {
    let boundary = |b: i64| if n > 0 && b == 0 { n } else { b };
    match loc {
        Location::Between(_, b) => Some((boundary(*b), false)),
        Location::Complement(inner) => match &**inner {
            Location::Between(_, b) => Some((boundary(*b), true)),
            _ => None,
        },
        _ => None,
    }
}

/// The site at boundary `k` of a sequence that is now `n` bases long (0: a line): `k^k+1`, `n^1` at the origin of a circle, `0^1` before the
/// first base of a line.
fn site_at(k: i64, minus: bool, n: i64) -> Option<Location> {
    let between = if n > 0 && (k <= 0 || k >= n) { Location::Between(n - 1, 0) } else { Location::Between(k - 1, k) };
    Some(if minus { Location::Complement(Box::new(between)) } else { between })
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

/// The last base (end, excluded) a location reaches.
fn max_end(loc: &Location) -> i64 {
    spans(loc).0.iter().map(|s| s.1).max().unwrap_or(0)
}

/// `loc` moved `by` bases (every position, the numbers of a location kept as text too).
pub fn shift(loc: &Location, by: i64) -> Location {
    let point = |x: i64| x + by;
    match loc {
        Location::Range((s, before), (e, after)) => Location::Range((s + by, before.clone()), (e + by, after.clone())),
        Location::Between(a, b) => Location::Between(a + by, b + by),
        Location::Complement(inner) => Location::Complement(Box::new(shift(inner, by))),
        Location::Join(v) => Location::Join(v.iter().map(|l| shift(l, by)).collect()),
        Location::Order(v) => Location::Order(v.iter().map(|l| shift(l, by)).collect()),
        Location::Bond(v) => Location::Bond(v.iter().map(|l| shift(l, by)).collect()),
        Location::OneOf(v) => Location::OneOf(v.iter().map(|l| shift(l, by)).collect()),
        Location::External(text, None) if !fuzzy_numbers(text).is_empty() => Location::External(map_fuzzy(text, point), None),
        Location::External(..) | Location::Gap(_) => loc.clone(),
    }
}

/// The unwrapped form of a feature on a circle of `n` bases after an edit: its first part starts inside the sequence (a part
/// that started in the second lap and lost its predecessors comes back by whole turns), and parts that touch at the origin are one.
fn normalize(loc: Location, n: i64) -> Location {
    let loc = match spans(&loc).0.first() {
        Some(&(s, _)) if s >= n => shift(&loc, -(s / n) * n),
        _ => loc,
    };
    merge_at_origin(&loc, n)
}

/// Parts of a join that meet exactly at the origin (one ends at a multiple of `n`, the next starts there) are one range.
/// A join with a single part is left alone unless it was a merge that made it single.
fn merge_at_origin(loc: &Location, n: i64) -> Location {
    let list = |v: &Vec<Location>, wrap: fn(Vec<Location>) -> Location| {
        let mut out: Vec<Location> = Vec::with_capacity(v.len());
        for l in v {
            let l = merge_at_origin(l, n);
            let touching = matches!((out.last(), &l), (Some(Location::Range(_, (e, _))), Location::Range((s, _), _)) if e == s && *e > 0 && *e % n == 0);
            if touching {
                if let (Some(Location::Range(_, end)), Location::Range(_, end2)) = (out.last_mut(), l) {
                    *end = end2;
                }
            } else {
                out.push(l);
            }
        }
        if out.len() == 1 && v.len() > 1 { out.pop().unwrap() } else { wrap(out) }
    };
    match loc {
        Location::Join(v) => list(v, Location::Join),
        Location::Order(v) => list(v, Location::Order),
        Location::Complement(inner) => Location::Complement(Box::new(merge_at_origin(inner, n))),
        other => other.clone(),
    }
}

/// Reading `loc` in order, a range that starts before the one read before it has gone round the origin: it and all after it move
/// up by `n`. This is the state of that walk.
struct Unroll {
    n: i64,
    shift: i64,
    last: i64,
}

impl Unroll {
    fn map(&mut self, loc: &Location) -> Location {
        match loc {
            Location::Range((s, before), (e, after)) => {
                if *s < self.last {
                    self.shift += self.n;
                }
                self.last = *s;
                Location::Range((s + self.shift, before.clone()), (e + self.shift, after.clone()))
            }
            Location::Complement(inner) => Location::Complement(Box::new(self.map(inner))),
            Location::Join(v) => Location::Join(v.iter().map(|l| self.map(l)).collect()),
            Location::Order(v) => Location::Order(v.iter().map(|l| self.map(l)).collect()),
            other => other.clone(),
        }
    }
}

/// File -> memory: the unwrapped form of a GenBank location on a circle of `n` bases (see the module text). The usual
/// `complement(join(4800..4862,1..20))` and the decreasing `join(complement(1..20),complement(4800..4862))` (parts in the order the
/// bottom strand reads them) both become the complement of one unwrapped range. A location already unwrapped is returned as it is.
pub fn wrap_in(loc: &Location, n: i64) -> Location {
    if n <= 0 {
        return loc.clone();
    }
    if let Location::Join(v) | Location::Order(v) = loc {
        // parts that are all `complement(a..b)`: the top strand reads them in the opposite order
        let plain: Option<Vec<Location>> = v
            .iter()
            .rev()
            .map(|l| match l {
                Location::Complement(inner) if matches!(**inner, Location::Range(..)) => Some((**inner).clone()),
                _ => None,
            })
            .collect();
        if let Some(plain) = plain.filter(|p| p.len() > 1) {
            let mut walk = Unroll { n, shift: 0, last: i64::MIN };
            let mapped: Vec<Location> = plain.iter().map(|l| walk.map(l)).collect();
            return if walk.shift > 0 { normalize(Location::Complement(Box::new(Location::Join(mapped))), n) } else { loc.clone() };
        }
    }
    normalize(Unroll { n, shift: 0, last: i64::MIN }.map(loc), n)
}

/// A range as the pieces the file writes: one per turn of the circle it covers (`4800..4862` and `1..20`). The `<` stays on the first,
/// the `>` on the last.
fn split_range(s: i64, before: &Before, e: i64, after: &After, n: i64) -> Vec<Location> {
    if s < 0 || e <= s || e <= n {
        return vec![Location::Range((s, before.clone()), (e, after.clone()))];
    }
    let mut out = Vec::new();
    let mut k = s / n;
    while k * n < e {
        let (lo, hi) = (s.max(k * n) - k * n, e.min((k + 1) * n) - k * n);
        out.push(Location::Range((lo, Before(before.0 && out.is_empty())), (hi, After(after.0 && (k + 1) * n >= e))));
        k += 1;
    }
    out
}

/// Memory -> file: the standard GenBank form of `loc` on a circle of `n` bases: a range that passes `n` is split at the origin
/// (`join(4800..4862,1..20)`, `complement(join(4800..4862,1..20))`). The inverse of `wrap_in`; what does not pass `n` is unchanged.
pub fn unwrap_out(loc: &Location, n: i64) -> Location {
    if n <= 0 {
        return loc.clone();
    }
    let list = |v: &Vec<Location>| -> Vec<Location> {
        v.iter()
            .flat_map(|l| match l {
                Location::Range((s, b), (e, a)) => split_range(*s, b, *e, a, n),
                other => vec![unwrap_out(other, n)],
            })
            .collect()
    };
    match loc {
        Location::Range((s, b), (e, a)) => {
            let mut parts = split_range(*s, b, *e, a, n);
            if parts.len() == 1 { parts.pop().unwrap() } else { Location::Join(parts) }
        }
        Location::Complement(inner) => Location::Complement(Box::new(unwrap_out(inner, n))),
        Location::Join(v) => Location::Join(list(v)),
        Location::Order(v) => Location::Order(list(v)),
        other => other.clone(),
    }
}

/// The part of `loc` inside a window of `len` bases that starts at `start` on a circle of `n` bases (`n` = 0: a linear sequence; the
/// window may pass the origin: `start + len > n`), as a location relative to the window start, unwrapped on a circle of `len`
/// bases (so a feature cut by the window start passes `len`); `None` when nothing of it is inside. This is what Copy (across
/// the origin or not) and Rotate use.
///
/// Each part of a join is cut and moved on its own, so the parts stay in their original order (a feature's own sequence is read
/// part after part). Neighbouring parts that end up touching are merged (`join(1..5,6..10)` reads the same as `1..10`).
pub fn clip_window(loc: &Location, start: i64, len: i64, n: i64) -> Option<Location> {
    let mut w = Window { start, len, n, shift: 0, last: i64::MIN };
    let parts = w.parts(loc);
    if parts.is_empty() {
        return None;
    }
    Some(merged(parts, if matches!(loc, Location::Order(_)) { Location::Order } else { Location::Join }))
}

/// The window of `clip_window`: bases `[start, start + len)` of the circle repeated (lap `k` starts at `start + k * n`).
struct Window {
    start: i64,
    len: i64,
    n: i64,
    shift: i64,
    last: i64,
}

impl Window {
    /// The laps of the window that can meet the stretch `[lo, hi)`.
    fn laps(&self, lo: i64, hi: i64) -> Vec<i64> {
        if self.n > 0 { ((lo - self.start - self.len).div_euclid(self.n)..=(hi - self.start).div_euclid(self.n)).collect() } else { vec![0] }
    }

    /// A range `[s, e)` as 0 or more pieces `(new start, new end, start was cut, end was cut)`, lowest bases first (one per lap
    /// of the window it meets). A piece that starts before the one read before it has gone round the window's own origin, so
    /// it moves up by `len`: the pieces stay in the unwrapped form.
    fn pieces(&mut self, s: i64, e: i64) -> Vec<(i64, i64, bool, bool)> {
        let mut out = Vec::new();
        for k in self.laps(s, e) {
            let base = self.start + k * self.n;
            let (lo, hi) = (s.max(base), e.min(base + self.len));
            if lo < hi {
                if lo - base < self.last {
                    self.shift += self.len;
                }
                self.last = lo - base;
                out.push((lo - base + self.shift, hi - base + self.shift, lo != s, hi != e));
            }
        }
        out
    }

    /// The flat list of pieces of `loc`, in order.
    fn parts(&mut self, loc: &Location) -> Vec<Location> {
        match loc {
            Location::Range((s, before), (e, after)) => self
                .pieces(*s, *e)
                .into_iter()
                // A "<" / ">" marker stays only on an end that was not cut.
                .map(|(a, b, cut_a, cut_b)| Location::Range((a, Before(before.0 && !cut_a)), (b, After(after.0 && !cut_b))))
                .collect(),
            Location::Between(a, _) => {
                // A site is ONE boundary: the gap after base `a` (the origin of a circle is `n`). It is kept when the window holds it,
                // its two ends included; on a whole turn of a circle those two ends are one boundary, the new origin.
                let k = a + 1;
                let at = self.laps(k, k).into_iter().map(|lap| k - self.start - lap * self.n).find(|j| (0..=self.len).contains(j));
                at.map(|j| if self.n > 0 && self.len == self.n && (j == 0 || j == self.len) { Location::Between(self.n - 1, 0) } else { Location::Between(j - 1, j) })
                    .into_iter()
                    .collect()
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
            // Text with ambiguous ends: the numbers are cut to the window like the ends of a range and shifted with it.
            Location::External(text, None) if !fuzzy_numbers(text).is_empty() => {
                let numbers = fuzzy_numbers(text);
                let (lo, hi) = (numbers.iter().min().unwrap() - 1, *numbers.iter().max().unwrap());
                let lap = self.laps(lo, hi).into_iter().find(|k| lo < self.start + k * self.n + self.len && hi > self.start + k * self.n);
                lap.map(|k| {
                    let base = self.start + k * self.n;
                    Location::External(map_fuzzy(text, |p| p.clamp(base, base + self.len) - base), None)
                })
                .into_iter()
                .collect()
            }
            // A part on another record has no base here: a copy holds the local parts only (a paste refuses the other kind).
            Location::External(..) => Vec::new(),
            Location::Gap(_) => vec![loc.clone()],
        }
    }
}

/// A location kept as text, read on the other strand of a sequence of `len` bases: `(10.20)..30` of 100 bases becomes
/// `complement(71..(81.91))`. None for anything else, and for a text this does not turn (a join inside it, another record).
pub fn mirror_text(loc: &Location, len: i64) -> Option<Location> {
    let (text, outer) = match loc {
        Location::External(t, None) => (t.as_str(), false),
        Location::Complement(inner) => match &**inner {
            Location::External(t, None) => (t.as_str(), true),
            _ => return None,
        },
        _ => return None,
    };
    let (inner, minus) = match text.strip_prefix("complement(").and_then(|t| t.strip_suffix(')')) {
        Some(t) => (t, !outer),
        None => (text, outer),
    };
    if !inner.chars().all(|c| c.is_ascii_digit() || "().<>^".contains(c)) || !inner.chars().any(|c| c.is_ascii_digit()) {
        return None;
    }
    // Read from the end: the numbers come out in the new order, each bracket and each < > turned round.
    let (mut out, mut digits) = (String::new(), String::new());
    for c in inner.chars().rev().chain(std::iter::once(' ')) {
        if c.is_ascii_digit() {
            digits.insert(0, c);
            continue;
        }
        let number = if digits.is_empty() { String::new() } else { (len + 1 - digits.parse::<i64>().ok()?).to_string() };
        digits.clear();
        if (c == '<' || c == '>') && !number.is_empty() {
            out.push(if c == '<' { '>' } else { '<' }); // the mark stays in front of its number
            out += &number;
            continue;
        }
        out += &number;
        out.push(match c {
            '(' => ')',
            ')' => '(',
            '<' => '>',
            '>' => '<',
            c => c,
        });
    }
    out.pop();
    let turned = Location::External(out, None);
    Some(if minus { turned } else { Location::Complement(Box::new(turned)) })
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
/// (+1 forward, -1 reverse). Used for drawing and overlap queries. A feature across the origin of a circle is as
/// it is held (see the module text): one range that passes the length of the sequence.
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
        // `20^21` is the gap between bases 20 and 21: at 0-based position 20, where the second base starts. `complement(20^21)` is the
        // same gap on the other strand.
        Location::Between(_, b) => {
            out.push((*b, *b));
            if reverse {
                *strand = -1;
            }
        }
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

    fn gb(text: &str) -> Location {
        Location::from_gb_format(text).unwrap()
    }

    #[test]
    fn t01_42_delete_rules() {
        assert_eq!(after_delete(&r(10, 20), 0, 5, 0), Some(r(5, 15))); // before: shift
        assert_eq!(after_delete(&r(10, 20), 5, 15, 0), Some(r(5, 10))); // overlaps start: trim
        assert_eq!(after_delete(&r(10, 20), 12, 14, 0), Some(r(10, 18))); // inside: shrink
        assert_eq!(after_delete(&r(10, 20), 10, 20, 0), None); // exactly covered: removed
        // after the range: untouched (point(x) = x for x <= start)
        assert_eq!(after_delete(&r(10, 20), 25, 30, 0), Some(r(10, 20)));
        // overlaps only the end: 15..25 removed -> end collapses onto 15, range trimmed to 10..15
        assert_eq!(after_delete(&r(10, 20), 15, 25, 0), Some(r(10, 15)));
        // complement(join(a,b)) losing one part collapses to complement(b)
        let cj = Location::Complement(Box::new(Location::Join(vec![r(0, 5), r(10, 20)])));
        assert_eq!(after_delete(&cj, 0, 5, 0), Some(Location::Complement(Box::new(r(5, 15)))));
    }

    #[test]
    fn t01_43_spans_and_strand() {
        let cj = Location::Complement(Box::new(Location::Join(vec![r(0, 5), r(10, 20)])));
        assert_eq!(spans(&cj), (vec![(0, 5), (10, 20)], -1));
        assert_eq!(spans(&r(3, 4)), (vec![(3, 4)], 1));
        // parts written in reading order (each complement(...)) list as complement(join(...)) does: lowest first
        let reading = Location::from_gb_format("join(complement(3000..3100),complement(2000..2100))").unwrap();
        let usual = Location::from_gb_format("complement(join(2000..2100,3000..3100))").unwrap();
        assert_eq!(spans(&reading), (vec![(1999, 2100), (2999, 3100)], -1));
        assert_eq!(spans(&reading), spans(&usual));
        // between bases: `20^21` is the gap after base 20 = 0-based position 20, a zero-width span (start == end), forward
        let between = gb("20^21");
        assert_eq!(between, Location::Between(19, 20));
        assert_eq!(spans(&between), (vec![(20, 20)], 1));
        // on the other strand it is the same boundary, read the other way
        assert_eq!(spans(&gb("complement(20^21)")), (vec![(20, 20)], -1));
    }

    /// A site between two bases is ONE boundary `k` (0..=n): the gap after base k. It is written `k^k+1` (`n^1` at the origin of a circle),
    /// so an edit moves the one boundary and the two numbers of the text stay neighbours. An insertion exactly at the site leaves it
    /// before the new bases; a deletion of a neighbour moves it to the junction.
    #[test]
    fn t01_45_a_site_between_two_bases_stays_between_two_bases_through_edits() {
        let n = 400; // a 400-base circle, the site `340^341` is the boundary after base 340
        let site = gb("340^341");
        assert_eq!(site, Location::Between(339, 340));
        let ins = |l: &Location, pos: i64, k: i64| after_insert(l, pos, k, n, true).to_gb_format();
        let del = |l: &Location, a: i64, b: i64| after_delete(l, a, b, n).map(|l| l.to_gb_format());
        // insertions: before the site it moves, at it and after it nothing changes
        assert_eq!(ins(&site, 339, 3), "343^344"); // just before base 340
        assert_eq!(ins(&site, 100, 3), "343^344");
        assert_eq!(ins(&site, 340, 3), "340^341"); // exactly at the site: the new bases come after it
        assert_eq!(ins(&site, 341, 3), "340^341");
        assert_eq!(ins(&site, 399, 3), "340^341");
        // deletions: the neighbours go, the site is where they were
        assert_eq!(del(&site, 339, 340).as_deref(), Some("339^340")); // the base before it
        assert_eq!(del(&site, 340, 341).as_deref(), Some("340^341")); // the base after it
        assert_eq!(del(&site, 339, 342).as_deref(), Some("339^340")); // both neighbours and one more
        assert_eq!(del(&site, 0, 10).as_deref(), Some("330^331"));
        assert_eq!(del(&site, 350, 360).as_deref(), Some("340^341"));
        // the other strand: the same boundary, still the other strand
        let minus = gb("complement(340^341)");
        assert_eq!(ins(&minus, 339, 3), "complement(343^344)");
        assert_eq!(ins(&minus, 340, 3), "complement(340^341)");
        assert_eq!(del(&minus, 339, 340).as_deref(), Some("complement(339^340)"));
        assert_eq!(spans(&after_insert(&minus, 339, 3, n, true)), (vec![(343, 343)], -1));
        // the origin of a circle: after the last base and before the first, however it is edited
        let origin = gb("400^1");
        assert_eq!(origin, Location::Between(399, 0));
        assert_eq!(ins(&origin, 0, 3), "403^1");
        assert_eq!(ins(&origin, 200, 3), "403^1");
        assert_eq!(ins(&origin, 400, 3), "403^1");
        assert_eq!(del(&origin, 0, 10).as_deref(), Some("390^1"));
        assert_eq!(del(&origin, 100, 110).as_deref(), Some("390^1"));
        assert_eq!(del(&origin, 390, 400).as_deref(), Some("390^1"));
        // a site that a deletion brings to the origin is the origin site
        assert_eq!(del(&gb("10^11"), 0, 10).as_deref(), Some("390^1"));
        // a line can have a site before its first base (`0^1`), and it stays there
        assert_eq!(after_delete(&site, 0, 340, 0).map(|l| l.to_gb_format()).as_deref(), Some("0^1"));
        assert_eq!(after_delete(&gb("0^1"), 5, 9, 0).map(|l| l.to_gb_format()).as_deref(), Some("0^1"));
        assert_eq!(after_insert(&gb("0^1"), 0, 3, 0, true).to_gb_format(), "0^1");
        assert_eq!(after_delete(&site, 0, 339, 0).map(|l| l.to_gb_format()).as_deref(), Some("1^2"));
        // the neighbours stay neighbours whatever the edit (the text of a bad site, `340^344`, is never made)
        for (pos, k) in [(0, 1), (339, 7), (340, 7), (341, 7), (399, 2)] {
            if let Location::Between(a, b) = after_insert(&site, pos, k, n, true) {
                assert_eq!(b, a + 1, "insert {k} at {pos}");
            }
        }
    }

    #[test]
    fn t01_40_the_file_form_and_the_memory_form_of_a_feature_across_the_origin() {
        // join(4800..4862,1..20) on 4862 bases is one range in memory and splits back to the same text
        let n = 4862;
        let j = gb("join(4800..4862,1..20)");
        assert_eq!(wrap_in(&j, n), r(4799, 4882));
        assert_eq!(unwrap_out(&r(4799, 4882), n).to_gb_format(), "join(4800..4862,1..20)");
        assert_eq!(unwrap_out(&wrap_in(&gb("complement(join(4800..4862,1..20))"), n), n).to_gb_format(), "complement(join(4800..4862,1..20))");
        // the bottom strand's own reading order is understood too (then written in the usual order)
        let dec = gb("join(complement(1..20),complement(4800..4862))");
        assert_eq!(wrap_in(&dec, n), Location::Complement(Box::new(r(4799, 4882))));
        // a gap between the parts keeps them apart; only the tail passes n
        assert_eq!(spans(&wrap_in(&gb("join(4800..4850,1..20)"), n)).0, vec![(4799, 4850), (4862, 4882)]);
        assert_eq!(unwrap_out(&wrap_in(&gb("join(4800..4850,1..20)"), n), n).to_gb_format(), "join(4800..4850,1..20)");
        // what does not cross the origin, and what is not understood, is untouched in both directions
        for text in ["1..20", "join(1..5,6..10)", "complement(join(10..20,30..40))", "(10.20)..30",
                     "J00194.1:100..202", "<4800..>4862", "join(complement(30..40),complement(10..20))", "join(5..10)"] {
            let l = gb(text);
            assert_eq!(wrap_in(&l, n).to_gb_format(), text, "{text}");
            assert_eq!(unwrap_out(&l, n).to_gb_format(), text, "{text}");
        }
        // markers stay on the outer ends
        assert_eq!(unwrap_out(&wrap_in(&gb("join(<4800..4862,1..>20)"), n), n).to_gb_format(), "join(<4800..4862,1..>20)");
        // a linear sequence is never wrapped
        assert_eq!(wrap_in(&j, 0), j);
    }

    #[test]
    fn t01_41_inserting_and_deleting_on_a_circle_keep_the_one_range() {
        let n = 4862;
        let thru = r(4799, 4882); // 4800..4862 + 1..20
        // inside the part after the origin: the range grows, the part before it moves
        assert_eq!(after_insert(&thru, 10, 5, n, true), r(4804, 4892));
        // exactly at the origin: the new bases are INSIDE the feature (part after the origin grows)
        assert_eq!(after_insert(&thru, 0, 5, n, true), r(4804, 4892));
        // at the end of the sequence: the part before it grows
        assert_eq!(after_insert(&thru, n, 5, n, true), r(4799, 4887));
        // before it, and after it
        assert_eq!(after_insert(&thru, 100, 5, n, true), r(4804, 4887));
        assert_eq!(after_insert(&thru, 20, 5, n, true), r(4804, 4887)); // at its end past the origin: moves, as a range at 20 would
        // bases that replace others (not typed) stay out at the origin: two parts with the new bases between, or after
        assert_eq!(spans(&after_insert(&thru, 0, 5, n, false)).0, vec![(4804, 4867), (4872, 4892)]);
        assert_eq!(spans(&after_insert(&thru, n, 5, n, false)).0, vec![(4799, 4862), (4867, 4887)]);
        // an exon that stops short of the origin: bases at the origin do NOT go in
        let split = Location::Join(vec![r(4799, 4850), r(4862, 4882)]);
        assert_eq!(spans(&after_insert(&split, 0, 5, n, true)).0, vec![(4804, 4855), (4872, 4892)]);
        // deleting: from the part after the origin, from the part before, all of the tail
        assert_eq!(after_delete(&thru, 5, 10, n), Some(r(4794, 4872)));
        assert_eq!(after_delete(&thru, 4800, 4810, n), Some(r(4799, 4872)));
        assert_eq!(after_delete(&thru, 0, 20, n), Some(r(4779, 4842)));
        // the first part gone: the rest comes back inside the sequence
        assert_eq!(after_delete(&split, 4799, 4850, n), Some(r(0, 20)));
        // the tail in the deleted part: it vanishes, the rest stays
        assert_eq!(after_delete(&split, 0, 30, n), Some(r(4769, 4820)));
        // no origin involved: the same as on a line
        assert_eq!(after_insert(&r(10, 20), 15, 3, n, true), r(10, 23));
        assert_eq!(after_insert(&r(10, 20), 15, 3, 0, true), r(10, 23));
    }

    #[test]
    fn t01_39_ambiguous_locations_move_and_have_a_widest_extent() {
        // `(10.20)..30` has its widest extent 10..30; edits move its numbers
        let fuzzy = gb("(10.20)..30");
        assert_eq!(spans(&fuzzy).0, vec![(9, 30)]);
        assert_eq!(spans(&after_insert(&fuzzy, 0, 5, 0, true)).0, vec![(14, 35)]);
        assert_eq!(spans(&after_delete(&fuzzy, 0, 5, 0).unwrap()).0, vec![(4, 25)]);
        assert_eq!(after_delete(&fuzzy, 0, 40, 0), None);
        assert_eq!(after_insert(&fuzzy, 0, 5, 0, true).to_gb_format(), "(15.25)..35");
        // inside a join, and complement(...) of one, the same
        let j = gb("complement(join(1..5,(10.20)..(30.40)))");
        assert_eq!(spans(&j), (vec![(0, 40)], -1));
        // read on the other strand of 100 bases: the numbers mirrored and in the new order, the strand turned; twice gives it back
        let turned = mirror_text(&fuzzy, 100).unwrap();
        assert_eq!((turned.to_gb_format(), spans(&turned)), ("complement(71..(81.91))".to_string(), (vec![(70, 91)], -1)));
        assert_eq!(mirror_text(&turned, 100).unwrap().to_gb_format(), "(10.20)..30");
        assert_eq!(mirror_text(&gb("<5..(20.30)"), 100).unwrap().to_gb_format(), "complement((71.81)..>96)");
        assert_eq!((mirror_text(&j, 100), mirror_text(&r(1, 5), 100), mirror_text(&gb("J00194.1:100..202"), 100)), (None, None, None));
        // another record has no extent here, and is not in a copy of a stretch (the local part of the same feature is)
        assert_eq!(clip_window(&gb("J00194.1:100..202"), 0, 50, 0), None);
        assert_eq!(clip_window(&gb("join(11..20,J00194.1:100..202)"), 5, 50, 0).unwrap().to_gb_format(), "6..15");
        assert!(spans(&gb("J00194.1:100..202")).0.is_empty());
        // a window cuts the numbers like the ends of a range and moves them
        assert_eq!(clip_window(&fuzzy, 5, 20, 100).unwrap().to_gb_format(), "(5.15)..21");
        assert_eq!(clip_window(&fuzzy, 50, 20, 100), None);
    }

    #[test]
    fn t01_44_clip_window_keeps_parts_in_reading_order() {
        // join(191..200,1..10) on a 200-base circle (one range in memory), cut so the window starts at base 6: old 190..199 -> 185..194,
        // old 0..4 -> 195..199 (touching: merged), old 5..9 -> 0..4 passing the end of the window: ONE range
        let j = r(190, 210);
        let got = clip_window(&j, 5, 200, 200).unwrap();
        assert_eq!(spans(&got).0, vec![(185, 205)]);
        assert_eq!(unwrap_out(&got, 200).to_gb_format(), "join(186..200,1..5)");
        // A window that does not cut anything: just a shift.
        assert_eq!(clip_window(&r(10, 20), 5, 50, 200), Some(r(5, 15)));
        assert_eq!(clip_window(&r(10, 20), 5, 50, 0), Some(r(5, 15)));
        // Outside the window: gone. Partly inside: clipped.
        assert_eq!(clip_window(&r(100, 120), 5, 50, 200), None);
        assert_eq!(clip_window(&r(0, 20), 10, 50, 200), Some(r(0, 10)));
        // The part after the origin of a feature through it is found a lap further on.
        assert_eq!(clip_window(&r(4799, 4882), 0, 100, 4862), Some(r(0, 20)));
        assert_eq!(clip_window(&r(4799, 4882), 4800, 100, 4862), Some(r(0, 82)));
        // A complement keeps its strand and its parts' order.
        let c = Location::Complement(Box::new(r(17, 23)));
        let got = clip_window(&c, 15, 10, 20).unwrap();
        assert_eq!(spans(&got), (vec![(2, 8)], -1));
        // A range split by the window start is one range that passes the window's length.
        assert_eq!(clip_window(&r(8, 14), 10, 20, 20), Some(r(18, 24)));
        assert_eq!(clip_window(&r(8, 14), 12, 20, 20), Some(r(16, 22)));
        // A window shorter than the circle that a feature wraps round: two parts in reading order.
        assert_eq!(spans(&clip_window(&r(12, 32), 10, 5, 20).unwrap()).0, vec![(2, 7)]);
        assert_eq!(unwrap_out(&clip_window(&r(12, 32), 10, 5, 20).unwrap(), 5).to_gb_format(), "join(3..5,1..2)");
    }

    /// A site between two bases follows a new origin and a copy like any feature: it is one boundary, kept at both ends of the window.
    #[test]
    fn t01_47_a_site_between_two_bases_follows_a_new_origin_and_a_copy() {
        let clip = |text: &str, start: i64, len: i64, n: i64| clip_window(&gb(text), start, len, n).map(|l| l.to_gb_format());
        // a 20-base circle that now starts at base 6 (0-based 5)
        assert_eq!(clip("20^1", 5, 20, 20).as_deref(), Some("15^16")); // the old origin
        assert_eq!(clip("5^6", 5, 20, 20).as_deref(), Some("20^1")); // the new origin
        assert_eq!(clip("10^11", 5, 20, 20).as_deref(), Some("5^6"));
        assert_eq!(clip("2^3", 5, 20, 20).as_deref(), Some("17^18"));
        assert_eq!(clip("complement(20^1)", 5, 20, 20).as_deref(), Some("complement(15^16)"));
        // a copy of bases 6..15 of a line: the sites at its two ends are kept, the next one out is not
        assert_eq!(clip("5^6", 5, 10, 0).as_deref(), Some("0^1"));
        assert_eq!(clip("15^16", 5, 10, 0).as_deref(), Some("10^11"));
        assert_eq!(clip("16^17", 5, 10, 0), None);
        assert_eq!(clip("4^5", 5, 10, 0), None);
        // a copy through the origin of a circle keeps the origin's site
        assert_eq!(clip("20^1", 15, 10, 20).as_deref(), Some("5^6"));
    }
}
