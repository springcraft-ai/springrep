//! Exact source sheets and independent queries against the moving body.

mod body;
pub(super) mod brent;
mod pinch;
pub(super) use pinch::solve as rank_drop;
#[cfg(test)]
mod reach;
mod section;
pub(super) mod sheets;
#[cfg(test)]
pub(super) mod tests;
#[cfg(test)]
pub(crate) use reach::Reach;
pub(super) use {
    body::{Body, Foot, Meshed, Part},
    section::Shape,
};
#[cfg(test)]
thread_local! {
    /// Set by a test to search as the plain methods do: every sample of a path's depth, a peak
    /// by golden section, a sign change by regula falsi.
    static PLAIN_SEARCH: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

#[cfg(test)]
fn plain_search() -> bool {
    PLAIN_SEARCH.get()
}
