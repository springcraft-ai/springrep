//! What holds across the modules of [`crate::ctx`]: every public function of the crate has a twin
//! there, every twin has its function, and a twin marks its context done when it returns, and only
//! then.

use super::{Ctx, Progress, Stage, step};
use crate::{
    Error,
    math::{Frame, Vec3},
    primitive,
};

/// Whether `ctx` reads done: the outermost operation under it has returned.
fn done(ctx: &Ctx) -> bool {
    ctx.progress()
        == Progress {
            stage: Stage::Done,
            done: 1,
            total: Some(1),
        }
}

/// Two overlapping cylinders, written as one file.
fn two_cylinders() -> String {
    let at = |x: f64| Frame::new(Vec3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let mut both = primitive::cylinder(&at(0.0), 2.0, 5.0, "c").unwrap();
    both.append(&primitive::cylinder(&at(1.0), 2.0, 5.0, "c").unwrap());
    crate::step::write(&both, "two").unwrap()
}

#[test]
fn a_function_marks_its_context_done_when_it_returns_and_not_when_it_fails() {
    let text = two_cylinders();
    let ctx = Ctx::new();
    step::read(&ctx, text.as_bytes(), "r").unwrap();
    assert!(done(&ctx));
    let ctx = Ctx::new();
    assert!(step::read(&ctx, b"not a STEP file", "r").is_err());
    assert_eq!(ctx.progress().stage, Stage::Reading);
    ctx.cancel();
    assert!(matches!(
        step::read(&ctx, text.as_bytes(), "r"),
        Err(Error::Cancelled)
    ));
    assert_eq!(ctx.progress().stage, Stage::Reading);
}

#[test]
fn a_read_of_a_part_is_done_once_at_the_end() {
    // Reading as one part reads the file, then unites its solids: the read inside does not mark
    // the context done.
    let text = two_cylinders();
    let ctx = Ctx::new();
    let part = step::read_part(&ctx, text.as_bytes(), "p").unwrap();
    assert_eq!(part.solid_ids().count(), 1);
    assert!(done(&ctx));
    ctx.cancel();
    assert!(matches!(
        step::read_part(&ctx, text.as_bytes(), "p"),
        Err(Error::Cancelled)
    ));
}

/// The module a source file's public functions are reached by, `None` for one outside the tree the
/// twins mirror. Every module flattens its submodules' functions into itself, but for
/// `mesh::display`.
fn module_of(rel: &str) -> Option<String> {
    let top = rel.split('/').next()?.trim_end_matches(".rs");
    if ["ctx", "lib", "error", "threads", "numeric"].contains(&top) || rel.contains("tests") {
        return None;
    }
    Some(if rel.starts_with("mesh/display") {
        "mesh::display".to_string()
    } else {
        top.to_string()
    })
}

/// The name of a `pub fn` declared at the start of `line`, after `indent` spaces, and whether its
/// first parameter is `ctx: &Ctx`, on that line or, where the parameters go one to a line, `next`.
fn declared(line: &str, next: &str, indent: usize) -> Option<(String, bool)> {
    let rest = line
        .strip_prefix(&" ".repeat(indent))?
        .strip_prefix("pub fn ")?;
    let (name, after) = rest.split_once('(')?;
    let first = if after.is_empty() {
        next.trim_start()
    } else {
        after
    };
    Some((name.to_string(), first.starts_with("ctx: &Ctx")))
}

#[test]
// It reads the crate's sources, which a WebAssembly host gives the test no files to reach; the
// sources are the same on every target, so the other targets' runs check them.
#[cfg_attr(target_os = "wasi", ignore = "reads the sources from disk")]
fn every_public_function_has_a_twin() {
    use std::collections::BTreeSet;
    let src = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut files = Vec::new();
    let mut dirs = vec![src.clone()];
    while let Some(dir) = dirs.pop() {
        for entry in std::fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
            } else if path.extension().is_some_and(|e| e == "rs") {
                let rel = path
                    .strip_prefix(&src)
                    .unwrap()
                    .to_string_lossy()
                    .replace('\\', "/");
                files.push((rel, std::fs::read_to_string(&path).unwrap()));
            }
        }
    }
    let (mut plain, mut twins) = (BTreeSet::new(), BTreeSet::new());
    for (rel, text) in &files {
        // Only a `pub fn` at the start of a line is counted: one inside a module of tests, at the
        // end of a file or anywhere, is indented.
        let lines: Vec<&str> = text.lines().collect();
        for (k, line) in lines.iter().enumerate() {
            let next = lines.get(k + 1).copied().unwrap_or("");
            if let Some(m) = module_of(rel) {
                match declared(line, next, 0) {
                    Some((name, false)) => {
                        plain.insert((m.clone(), name));
                    }
                    Some((name, true)) => {
                        twins.insert((m.clone(), name));
                    }
                    None => {}
                }
                // Twins declared in a module inside the module they mirror, as `mesh::twins`.
                if let Some((name, true)) = declared(line, next, 4) {
                    twins.insert((m.clone(), name));
                }
            }
            if let Some(m) = rel.strip_prefix("ctx/").map(|m| m.trim_end_matches(".rs")) {
                if let Some((name, true)) = declared(line, next, 0) {
                    twins.insert((m.to_string(), name));
                }
                if let Some((name, true)) = declared(line, next, 4) {
                    twins.insert((format!("{m}::display"), name));
                }
            }
        }
    }
    // Every module's: a module new to the crate needs its twins as much as one already here.
    assert!(plain.len() > 100, "{} public functions found", plain.len());
    let missing: Vec<_> = plain.difference(&twins).collect();
    assert!(missing.is_empty(), "no twin in crate::ctx: {missing:?}");
    let orphans: Vec<_> = twins.difference(&plain).collect();
    assert!(orphans.is_empty(), "a twin of nothing: {orphans:?}");
}
