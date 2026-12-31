//! An experiment does the same work each frame whatever the machine: `World::experiment`.

use phys::budget::{Task, TaskKind};
use phys::control::{Admin, Command, Outcome, Roster};
use phys::engine::{default_spec, galaxy, World};
use phys::ids::NodeIdx;
use phys::math::v3;
use phys::observe::Observer;
use phys::persist::{decode, encode};
use phys::solvers::SolverKind;
use phys::units::*;

/// A galaxy looked at down to a molecule: far more than a frame holds, so what is left for later matters.
fn crowded() -> World {
    let mut w = World::new(galaxy(0x1234, 1e9), 20.0);
    let root = w.tree.root;
    w.add_observer(Observer { anchor: root, offset: v3(8.0 * KPC, 0.0, 0.0), look: v3(-1.0, 0.0, 0.0), field: 3.2, angular_resolution: 1e-9, horizon: 1e4 * YEAR, priority: 1000.0, ..Default::default() });
    w.gate = phys::causal::CausalGate::new(1e4 * YEAR);
    for n in w.drill_to(root, Tier::Molecular.max_radius(), &default_spec) {
        w.tree.pin(n);
    }
    w
}

/// `frames` frames on a machine that takes `slow` times as long as the estimates over everything, and is asked for
/// frames of a length to go with it: the bits of all there is after each, and which nodes were solved.
fn run(w: &mut World, frames: usize, slow: f64) -> Vec<(u64, Vec<u32>)> {
    (0..frames)
        .map(|_| {
            for solver in [None, Some(SolverKind::Gravity), Some(SolverKind::GravityHydro), Some(SolverKind::Hydro), Some(SolverKind::MolecularDynamics), Some(SolverKind::Statistical)] {
                for kind in if solver.is_some() { vec![TaskKind::Step] } else { vec![TaskKind::Materialise, TaskKind::Coarsen, TaskKind::Grow] } {
                    let t = Task { node: NodeIdx(0), kind, solver, cost_us: 1.0, lateness: 1.0, urgency: 1.0, error: 1.0, bytes: 0 };
                    (0..20).for_each(|_| w.budget.observe_task(&t, slow));
                }
            }
            let plan = w.step_frame(40_000.0 + 1000.0 * slow);
            let mut h = 0xcbf2_9ce4_8422_2325u64;
            let mut add = |x: f64| h = (h ^ x.to_bits()).wrapping_mul(0x1000_0000_01b3).rotate_left(7);
            for n in w.tree.nodes.iter().filter(|n| n.alive) {
                [n.time, n.last_solved, n.matter.mass, n.matter.temperature, n.motion.offset.x, n.motion.velocity.y].into_iter().for_each(&mut add);
                n.bodies.iter().for_each(|b| [b.pos.x, b.pos.y, b.pos.z, b.vel.x, b.vel.y, b.vel.z, b.mass].into_iter().for_each(&mut add));
            }
            (h, plan.accepted.iter().map(|t| t.node.0).collect())
        })
        .collect()
}

#[test]
fn an_experiment_repeats_however_fast_the_machine_is() {
    const FRAMES: usize = 8;
    // The ordinary way first: the machine's speed does decide what is done, or this test says nothing.
    let [quick, slow] = [0.5, 30.0].map(|s| run(&mut crowded(), FRAMES, s));
    println!("kept to its time: {:?}\n             and: {:?}", quick.iter().map(|x| &x.1).collect::<Vec<_>>(), slow.iter().map(|x| &x.1).collect::<Vec<_>>());
    assert!(quick != slow, "the speed of the machine made no difference to a crowded world");
    let [quick, slow] = [0.5, 30.0].map(|s| {
        let mut w = crowded();
        assert!(w.experiment(Some(50_000.0)));
        run(&mut w, FRAMES, s)
    });
    println!("as an experiment: {:?}", quick.iter().map(|x| &x.1).collect::<Vec<_>>());
    assert!(quick == slow, "an experiment took another course on a slower machine");
    assert!(quick.iter().any(|f| !f.1.is_empty()));
}

/// The world's own setting: it is there after a save, a command sets it and lets it go, and nonsense is refused.
#[test]
fn an_experiment_is_the_worlds_and_is_saved_with_it() {
    let mut w = World::new(galaxy(7, 1e9), 20.0);
    let mut roster = Roster::new();
    let mut ask = |w: &mut World, frame_us: f64| roster.apply(w, &Command::Admin(Admin::Experiment { frame_us }));
    assert_eq!(w.budget.stated_us, None);
    assert_eq!(ask(&mut w, 25_000.0), Outcome::Accepted);
    let back = World::from_snapshot(decode(&encode(w.view())).expect("a world"), 20.0);
    assert_eq!(back.budget.stated_us, Some(25_000.0));
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(ask(&mut w, bad), Outcome::Refused(_)));
        assert_eq!(w.budget.stated_us, Some(25_000.0));
    }
    assert_eq!(ask(&mut w, 0.0), Outcome::Accepted);
    assert_eq!(w.budget.stated_us, None);
}
