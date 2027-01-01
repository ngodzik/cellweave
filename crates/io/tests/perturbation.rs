//! A perturbation of the cells' networks, end to end: its pacing, the
//! network it presses on, and the field it comes in by (chapter 29).

#![allow(clippy::unwrap_used)]

use cellweave_core::{
    CellInputs, Concentration, DiffusionField, NetworkSpec, OxygenSource, Pacing, Perturbation,
    SignalingNetwork, TimeStep,
};
use cellweave_engine::simulation::{
    DEFAULT_MAX_CELLS, DEFAULT_SEED, DIVISION_RATIO, Running, Scenario,
};
use cellweave_engine::{Network, Simulation};

fn perturbed() -> NetworkSpec {
    cellweave_io::shipped_network("fuller-cell-perturbed").unwrap()
}

fn fuller() -> NetworkSpec {
    cellweave_io::shipped_network("fuller-cell").unwrap()
}

fn inputs(o2: f64, perturbation: f64) -> CellInputs {
    CellInputs {
        o2: Concentration(o2),
        egf: Concentration(0.2),
        vegf: Concentration(0.0),
        crowding: Concentration(0.0),
        stress: Concentration(0.0),
        waste: Concentration(0.0),
        necrotic_factor: Concentration(0.0),
        perturbation: Concentration(perturbation),
    }
}

/// The network of `spec`, settled under `o2` and `perturbation`.
fn settled(spec: &NetworkSpec, o2: f64, perturbation: f64) -> Network {
    let mut net = Network::from_spec(spec, 100).unwrap();
    for _ in 0..600 {
        net.step(TimeStep(1.0), &inputs(o2, perturbation));
    }
    net
}

fn level(net: &Network, name: &str) -> f64 {
    let i = net.node_names().iter().position(|n| n == name).unwrap();
    net.state().values[i].0
}

fn scenario(perturbation: Option<Perturbation>) -> Scenario {
    Scenario {
        width: 80,
        height: 80,
        depth: 1,
        max_cells: DEFAULT_MAX_CELLS,
        temperature: 10.0,
        oxygen_source: OxygenSource::Bath,
        oxygen_uptake: 0.0003,
        seed: DEFAULT_SEED,
        mutation_rate: 0.0,
        suppress: Vec::new(),
        suppress_before: None,
        rewiring: 0.0,
        seeding: Default::default(),
        exposure: None,
        lesion: None,
        revert: None,
        angiogenesis: None,
        immunity: None,
        tracing: None,
        debris_loss: None,
        sweeps_per_step: 1,
        cycle: None,
        contact_order: 1,
        waste: None,
        necrotic_factor: None,
        perturbation,
        still_medium: None,
    }
}

fn paced(start: u64, pacing: Pacing) -> Perturbation {
    Perturbation {
        intensity: 1.0,
        uptake: 0.001,
        start,
        pacing,
    }
}

fn run(scenario: Scenario, steps: u32) -> Simulation<Running> {
    let (mut sim, _) = Simulation::new(scenario, &perturbed())
        .unwrap()
        .start()
        .unwrap();
    for _ in 0..steps {
        sim.step().unwrap();
    }
    sim
}

#[test]
fn a_pacing_is_on_when_it_says() {
    let continuous = paced(5, Pacing::Continuous);
    assert!(!continuous.is_on(4, false, 1000));
    assert!(continuous.is_on(5, false, 0));

    let periodic = paced(10, Pacing::Periodic { on: 3, off: 2 });
    let on: Vec<bool> = (8..20).map(|mcs| periodic.is_on(mcs, false, 0)).collect();
    assert_eq!(
        on,
        [
            false, false, true, true, true, false, false, true, true, true, false, false
        ]
    );
}

#[test]
fn a_tracked_pacing_follows_the_population_and_remembers_between_its_bounds() {
    let tracked = paced(
        10,
        Pacing::Tracked {
            above: 40,
            below: 20,
        },
    );
    // Before its start it is off, however many cells there are.
    assert!(!tracked.is_on(9, false, 100));
    // Switched on at its upper bound, off at its lower one.
    assert!(tracked.is_on(10, false, 40));
    assert!(!tracked.is_on(10, true, 20));
    // Between the two it stays as it was.
    assert!(tracked.is_on(10, true, 30));
    assert!(!tracked.is_on(10, false, 30));
}

#[test]
fn out_of_reach_the_perturbed_cell_is_the_fuller_cell() {
    for o2 in [1.0, 0.3] {
        let (a, b) = (settled(&perturbed(), o2, 0.0), settled(&fuller(), o2, 0.0));
        for node in ["mek", "erk", "rb", "bcl2"] {
            assert!(
                (level(&a, node) - level(&b, node)).abs() < 1e-9,
                "{node} at oxygen {o2}: {} against {}",
                level(&a, node),
                level(&b, node)
            );
        }
        // BIM adds a little to BAX: a chance of starting apoptosis of about
        // one in ten thousand a step, where the fuller cell has none.
        assert!(a.apoptosis().unwrap() < 0.0002);
    }
}

#[test]
fn under_the_perturbation_a_cell_stops_growing_and_starts_dying() {
    let free = settled(&perturbed(), 1.0, 0.0);
    let held = settled(&perturbed(), 1.0, 1.0);
    assert!(level(&held, "mek") < level(&free, "mek") / 3.0);
    assert!(level(&held, "erk") < 0.05, "ERK {}", level(&held, "erk"));
    assert!(level(&held, "bim") > 0.9, "BIM {}", level(&held, "bim"));

    let reaches =
        |net: &Network| f64::from(net.mechanics().target_volume.0) >= DIVISION_RATIO * 100.0;
    assert!(reaches(&free), "a free cell asks for a size it divides at");
    assert!(!reaches(&held), "a held cell does not");

    let chance = held.apoptosis().unwrap();
    assert!(
        (0.01..0.03).contains(&chance),
        "about one chance in a hundred a step: {chance}"
    );
    // And by degrees: half the level kills less than all of it.
    let half = settled(&perturbed(), 1.0, 0.25).apoptosis().unwrap();
    assert!(half > 0.001 && half < chance, "at a quarter: {half}");
}

#[test]
fn without_a_perturbation_there_is_no_field() {
    let sim = run(scenario(None), 60);
    assert!(sim.perturbation().is_none());
    assert_eq!(sim.measure().perturbation, 0.0);
    assert_eq!(sim.perturbed_steps(), 0);
}

#[test]
fn the_perturbation_comes_in_from_the_bath_and_is_taken_up_on_its_way() {
    let sim = run(scenario(Some(paced(100, Pacing::Continuous))), 102);
    let field = sim.perturbation().unwrap();
    let (w, h) = field.dims();
    assert!((field.concentration_at(0, 0) - 1.0).abs() < 1e-9);
    let lowest = (0..h)
        .flat_map(|y| (0..w).map(move |x| (x, y)))
        .map(|(x, y)| field.concentration_at(x, y))
        .fold(f64::INFINITY, f64::min);
    assert!(lowest < 0.99, "the tissue took some up: lowest {lowest}");
    assert_eq!(sim.measure().perturbation, 1.0);
    assert_eq!(sim.perturbed_steps(), 2);
}

#[test]
fn a_tracked_perturbation_lets_go_of_a_tissue_it_has_brought_down() {
    // Switched on once the tissue has grown to twelve cells and off at six:
    // it goes on, cells die of it, and it goes off again.
    let tracked = Pacing::Tracked {
        above: 12,
        below: 6,
    };
    let (mut sim, _) = Simulation::new(scenario(Some(paced(0, tracked))), &perturbed())
        .unwrap()
        .start()
        .unwrap();
    let mut levels = Vec::new();
    for _ in 0..700 {
        levels.push(sim.step().unwrap().perturbation);
    }
    let first_on = levels.iter().position(|&l| l > 0.0);
    assert!(first_on.is_some(), "it went on");
    let off_again = levels[first_on.unwrap()..].contains(&0.0);
    assert!(off_again, "and off again once the tissue had fallen");
    assert!(sim.gone() > 0, "cells died of it");
}

#[test]
fn a_perturbation_that_cannot_work_is_refused() {
    let bad = |p: Perturbation| Simulation::new(scenario(Some(p)), &perturbed()).is_err();
    assert!(bad(Perturbation {
        intensity: -1.0,
        ..paced(0, Pacing::Continuous)
    }));
    assert!(bad(Perturbation {
        uptake: 0.0,
        ..paced(0, Pacing::Continuous)
    }));
    assert!(bad(paced(0, Pacing::Periodic { on: 0, off: 5 })));
    assert!(bad(paced(
        0,
        Pacing::Tracked {
            above: 10,
            below: 10
        }
    )));
}

#[test]
fn a_cell_that_has_lost_the_hold_on_mek_counts_as_insensitive() {
    // The same network with the perturbation's hold on MEK a hundredth of
    // what it was: what a run of mutations on that one rate would leave.
    let mut loose = perturbed();
    let mek = loose.nodes.iter_mut().find(|n| n.name == "mek").unwrap();
    for term in &mut mek.terms {
        if let cellweave_core::Term::InhibitedBy { source, rate, .. } = term
            && source == "perturbation"
        {
            *rate /= 100.0;
        }
    }
    let (held, slipped) = (settled(&perturbed(), 1.0, 0.5), settled(&loose, 1.0, 0.5));
    let (a, b) = (held.apoptosis().unwrap(), slipped.apoptosis().unwrap());
    assert!(b < a / 2.0, "chance {b} against {a}");
}
