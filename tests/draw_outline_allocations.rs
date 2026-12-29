use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use springrep::blend::fillet_edges;
use springrep::draw::{self, Kind, Piece};
use springrep::math::{Frame, Point3, Transform, Vec3};
use springrep::primitive::block;
use springrep::tol;
use springrep::topo::Brep;

struct CountingAlloc;

static ALLOCS: AtomicUsize = AtomicUsize::new(0);
static COUNT_LOCK: Mutex<()> = Mutex::new(());

unsafe impl GlobalAlloc for CountingAlloc {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let ptr = unsafe { System.alloc(layout) };
        if !ptr.is_null() {
            ALLOCS.fetch_add(1, Ordering::Relaxed);
        }
        ptr
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        let ptr = unsafe { System.alloc_zeroed(layout) };
        if !ptr.is_null() {
            ALLOCS.fetch_add(1, Ordering::Relaxed);
        }
        ptr
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        let out = unsafe { System.realloc(ptr, layout, new_size) };
        if !out.is_null() {
            ALLOCS.fetch_add(1, Ordering::Relaxed);
        }
        out
    }
}

#[global_allocator]
static ALLOC: CountingAlloc = CountingAlloc;

#[test]
fn filleted_box_scene_avoids_per_sample_in_face_allocations() {
    let _guard = COUNT_LOCK.lock().unwrap();
    let boxed = block(&Frame::WORLD, Vec3::new(40.0, 20.0, 15.0), "box").unwrap();
    let edges: Vec<_> = boxed.edge_ids().collect();
    let body = fillet_edges(&boxed, &edges, 3.0, "f").unwrap();
    let dir = Vec3::new(-1.0, 1.0, -1.0).unit().unwrap();

    // Warm face memos before counting steady-state allocations in draw::scene.
    for _ in 0..2 {
        let _ = draw::scene(&[&body], dir, 0.01, true).unwrap();
    }

    let before = ALLOCS.load(Ordering::Relaxed);
    let pieces = draw::scene(&[&body], dir, 0.01, true).unwrap();
    let allocs = ALLOCS.load(Ordering::Relaxed) - before;

    assert_eq!(body.face_count(), 26);
    assert_eq!(pieces.len(), 72);
    let outlines: Vec<&Piece> = pieces.iter().filter(|p| p.kind == Kind::Outline).collect();
    assert_eq!(outlines.len(), 12);
    assert!(outlines.iter().all(|p| p.visible));
    let ends: Vec<Point3> = outlines
        .iter()
        .flat_map(|p| [p.points[0], *p.points.last().unwrap()])
        .collect();
    for (k, &end) in ends.iter().enumerate() {
        assert!(
            ends.iter()
                .enumerate()
                .any(|(m, &other)| m != k && end.dist(other) <= tol::LINEAR),
            "outline end {end:?} does not join another outline"
        );
    }
    for piece in &pieces {
        let (curve, a, z) = piece.curve.as_ref().unwrap();
        assert!(piece.points[0].dist(curve.eval(*a)) <= tol::LINEAR);
        assert!(piece.points.last().unwrap().dist(curve.eval(*z)) <= tol::LINEAR);
    }

    assert!(
        allocs < 5_000,
        "expected fewer than 5000 allocations per draw::scene call, got {allocs}"
    );
}

#[test]
fn stacked_blocks_scene_avoids_per_ray_bvh_stack_allocations() {
    let _guard = COUNT_LOCK.lock().unwrap();
    let base = block(&Frame::WORLD, Vec3::new(10.0, 8.0, 4.0), "b").unwrap();
    let bodies: Vec<Brep> = (0..20)
        .map(|k| {
            let mut b = base.clone();
            let a = 0.25 * k as f64;
            b.transform(&Transform::rotation(Point3::ZERO, Vec3::Z, a).then(
                &Transform::translation(Vec3::new(
                    (k % 3) as f64 * 2.0,
                    ((k + 1) % 3) as f64 * 1.5,
                    6.0 * k as f64,
                )),
            ));
            b
        })
        .collect();
    let refs: Vec<&Brep> = bodies.iter().collect();
    let dir = Vec3::new(0.3, -0.4, -0.86).unit().unwrap();
    // Warm body ray caches before counting steady-state allocations.
    for _ in 0..2 {
        let _ = draw::scene(&refs, dir, 0.05, false).unwrap();
    }

    let before = ALLOCS.load(Ordering::Relaxed);
    let pieces = draw::scene(&refs, dir, 0.05, false).unwrap();
    let allocs = ALLOCS.load(Ordering::Relaxed) - before;

    assert!(!pieces.is_empty());
    assert!(
        allocs < 7_500,
        "expected fewer than 7500 allocations per draw::scene call on 20 stacked blocks, got {allocs}"
    );
}
