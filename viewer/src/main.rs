//! cellweave-viewer: watch a simulation run.
//!
//! Usage:
//!
//! ```text
//! cellweave-viewer [--config <path>] [--seed <n>] [--view fate|oxygen|clone|stress|perturbation|vegf|flow]
//!                  [--beside <path> | --undo <clone>,<clone>... [--undo-at <step>]]
//!                  [--batch <steps>] [--zoom <factor>] [--spin] [--no-panel]
//!                  [--protein <name>] [--open <x>,<y> [--open-at <step>] [--follow]]
//!                  [--window <w>x<h>]
//!                  [--record <dir> [--until <step>]]
//! ```
//!
//! `--batch` sets how many steps are taken between two pictures, `--zoom`
//! starts the camera that many times closer, `--spin` starts it turning and
//! `--no-panel` hides the panel. `--protein` colours the cells by one
//! protein of their network, by its name in the file. `--open` opens the cell under a pixel of
//! the first run, at the first step or at `--open-at`, as a click on it
//! would, and `--follow` keeps the camera on it; `--window` sets the size
//! of the window, and so of every frame recorded. With
//! `--record`, every step the run newly shows is saved to the directory as
//! `frame_<step>.png`, taken from what the renderer draws rather than from
//! the screen, and with `--until` the viewer quits after that step, or when
//! the run stops: the frames make an animation of the run.
//!
//! With `--beside`, a second configuration runs to the right of the first,
//! under the first's seed. With `--undo`, the right is the same run with the
//! named clones' mutations undone at one step, by default the step its lesion
//! appears at: the two are the same run, to the last bit, until then. Either
//! way the two are stepped together, and the panel says when they part.
//!
//! It runs the same [`cellweave_engine::Simulation`] the command line runs,
//! under the same seed, so what it shows at a given step is what the command
//! line writes at that step. The tissue is drawn as a surface in relief, in
//! HDR: each cell a dome coloured by what it is doing, lit from the side so
//! its shape casts a shadow, and glowing from within while it lives. Births
//! flash and deaths flare, so the structure a run produces, a starving core
//! or a cord around its vessel, is visible at a glance and so is its motion.
//!
//! Space pauses, R restarts, H flattens the relief, A turns the camera on
//! its own, and the mouse turns and zooms it. A click on a cell opens it: a
//! window draws its network as it stands, what it reads, and what it does
//! with it.

#![deny(unsafe_code)]

mod diagram;
mod glow;
mod inspect;
mod orbit;
mod paint;
mod panel;
mod record;
mod relief;
mod runner;
mod volume;

use anyhow::{Result, anyhow};
use bevy::camera::visibility::NoFrustumCulling;
use bevy::core_pipeline::tonemapping::Tonemapping;
use bevy::light::CascadeShadowConfigBuilder;
use bevy::post_process::bloom::Bloom;
use bevy::prelude::*;
use bevy_egui::{EguiPlugin, EguiPrimaryContextPass};
use cellweave_core::{CloneId, NetworkSpec};
use cellweave_engine::Scenario;
use cellweave_engine::simulation::Reversion;
use cellweave_io::SimConfig;

/// What is being watched: the scenario and the hypothesis, kept so that a
/// restart starts the very same run again. The first run on screen is also a
/// resource, the one the panel describes.
#[derive(Resource, Clone)]
pub struct Experiment {
    /// The configuration file it came from, for the title and the panel.
    pub label: String,
    /// The box, the oxygen source, the seed.
    pub scenario: Scenario,
    /// The network every cell carries.
    pub spec: NetworkSpec,
}

/// The word after `name` on the command line, if `name` is there.
fn value_of(args: &[String], name: &str) -> Option<String> {
    args.windows(2).find(|w| w[0] == name).map(|w| w[1].clone())
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let config_path = args
        .windows(2)
        .find(|w| w[0] == "--config")
        .map(|w| w[1].as_str());

    let mut config = match config_path {
        Some(p) => SimConfig::from_file(p).map_err(|e| anyhow!("loading config {p}: {e}"))?,
        None => SimConfig::default(),
    };
    // --seed, as on the command line, so a history found by a campaign can be
    // watched.
    if let Some(w) = args.windows(2).find(|w| w[0] == "--seed") {
        config.seed = w[1]
            .parse()
            .map_err(|e| anyhow!("--seed must be an integer: {e}"))?;
    }
    let view = match args.windows(2).find(|w| w[0] == "--view") {
        None => paint::View::default(),
        Some(w) => match w[1].as_str() {
            "fate" => paint::View::Fate,
            "oxygen" => paint::View::Oxygen,
            "clone" => paint::View::Clone,
            "stress" => paint::View::Stress,
            "perturbation" => paint::View::Perturbation,
            "vegf" => paint::View::Vegf,
            "flow" => paint::View::Flow,
            other => {
                return Err(anyhow!(
                    "--view {other}: expected fate, oxygen, clone, stress, perturbation, vegf or flow"
                ));
            }
        },
    };
    let spec = config.load_network(config_path)?;
    // --protein colours the tissue by one protein from the start, as a click
    // on it in the panel or in an open cell would.
    let view = match value_of(&args, "--protein") {
        None => view,
        Some(name) => spec
            .nodes
            .iter()
            .position(|n| n.name == name)
            .map(paint::View::Protein)
            .ok_or_else(|| anyhow!("--protein {name}: the network has no such node"))?,
    };
    let experiment = Experiment {
        label: config_path.unwrap_or("the default spheroid").to_owned(),
        scenario: config.scenario(config_path)?,
        spec,
    };
    let mut sides = vec![Side {
        experiment: experiment.clone(),
        name: "as it ran".to_owned(),
    }];
    if let Some(w) = args.windows(2).find(|w| w[0] == "--beside") {
        let path = w[1].as_str();
        let other =
            SimConfig::from_file(path).map_err(|e| anyhow!("loading config {path}: {e}"))?;
        let mut scenario = other.scenario(Some(path))?;
        scenario.seed = experiment.scenario.seed;
        if (scenario.width, scenario.height)
            != (experiment.scenario.width, experiment.scenario.height)
        {
            return Err(anyhow!(
                "--beside {path}: the two boxes must be the same size"
            ));
        }
        sides.push(Side {
            experiment: Experiment {
                label: path.to_owned(),
                scenario,
                spec: other.load_network(Some(path))?,
            },
            name: std::path::Path::new(path)
                .file_stem()
                .map_or_else(|| path.to_owned(), |s| s.to_string_lossy().into_owned()),
        });
    } else if let Some(w) = args.windows(2).find(|w| w[0] == "--undo") {
        let clones = w[1]
            .split(',')
            .map(|c| c.trim().parse::<u32>().map(CloneId))
            .collect::<Result<Vec<_>, _>>()
            .map_err(|e| anyhow!("--undo takes clone numbers separated by commas: {e}"))?;
        let at = match args.windows(2).find(|w| w[0] == "--undo-at") {
            Some(w) => w[1]
                .parse()
                .map_err(|e| anyhow!("--undo-at must be a step: {e}"))?,
            None => experiment
                .scenario
                .lesion
                .as_ref()
                .map(|l| l.at)
                .ok_or_else(|| anyhow!("--undo needs --undo-at <step> when there is no lesion"))?,
        };
        let names: Vec<String> = clones.iter().map(|c| c.0.to_string()).collect();
        let mut scenario = experiment.scenario.clone();
        scenario.revert = Some(Reversion { clones, at });
        sides.push(Side {
            experiment: Experiment {
                scenario,
                ..experiment.clone()
            },
            name: format!("clone {} undone at step {at}", names.join(", ")),
        });
    }

    let flag = |name: &str| args.iter().any(|a| a == name);
    let value = |name: &str| value_of(&args, name);
    let mut pace = runner::Pace::default();
    if let Some(n) = value("--batch") {
        pace.steps_per_batch = n
            .parse()
            .map_err(|e| anyhow!("--batch must be a whole number of steps: {e}"))?;
    }
    let mut orbit = orbit::Orbit::framing(&experiment.scenario, sides.len());
    if let Some(z) = value("--zoom") {
        let factor: f32 = z
            .parse()
            .map_err(|e| anyhow!("--zoom must be a number, how many times closer: {e}"))?;
        orbit = orbit.zoomed(factor);
    }
    orbit.spinning = flag("--spin");
    let mut inspected = inspect::Inspected::default();
    if let Some(at) = value("--open") {
        let (x, y) = at
            .split_once(',')
            .and_then(|(x, y)| Some((x.trim().parse().ok()?, y.trim().parse().ok()?)))
            .ok_or_else(|| anyhow!("--open takes a pixel, x,y"))?;
        let step = value("--open-at")
            .map(|n| n.parse::<u64>())
            .transpose()
            .map_err(|e| anyhow!("--open-at must be a step: {e}"))?
            .unwrap_or(0);
        inspected = inspected.opening(x, y, step, flag("--follow"));
    }
    let resolution = value("--window")
        .map(|size| {
            size.split_once('x')
                .and_then(|(w, h)| Some((w.parse::<u32>().ok()?, h.parse::<u32>().ok()?)))
                .ok_or_else(|| anyhow!("--window takes a size, WIDTHxHEIGHT"))
        })
        .transpose()?;
    let recording = match value("--record") {
        None => None,
        Some(dir) => {
            std::fs::create_dir_all(&dir).map_err(|e| anyhow!("--record {dir}: {e}"))?;
            let until = value("--until")
                .map(|n| n.parse::<u64>())
                .transpose()
                .map_err(|e| anyhow!("--until must be a step: {e}"))?;
            Some(record::Recording::new(dir.into(), until))
        }
    };

    let mut app = App::new();
    if let Some(recording) = recording {
        app.insert_resource(recording);
    }
    app.add_plugins(DefaultPlugins.set(WindowPlugin {
        primary_window: Some(Window {
            title: format!("cellweave · {}", experiment.label),
            resolution: resolution.map_or_else(default, |(w, h)| (w, h).into()),
            ..default()
        }),
        ..default()
    }))
    .add_plugins(EguiPlugin::default())
    .insert_resource(ClearColor(paint::BACKGROUND))
    .insert_resource(pace)
    .insert_resource(runner::Divergence::default())
    .insert_resource(orbit)
    .insert_resource(panel::Shown(!flag("--no-panel")))
    .insert_resource(inspected)
    .insert_resource(Sides(sides))
    .insert_resource(view)
    .insert_resource(experiment)
    .add_systems(Startup, (setup, inspect::spawn_halo))
    .add_systems(
        Update,
        (
            runner::keys,
            runner::collect,
            runner::compare,
            inspect::read,
            // Between the two: the simulation is back from the pool and
            // not yet sent off again, the one moment it can be read.
            paint::repaint,
            glow::retarget,
            relief::retarget,
            volume::rebuild,
            runner::dispatch,
            orbit::steer,
            orbit::spin,
            inspect::pick,
            inspect::follow,
            inspect::halo,
            relief::toggle,
            volume::toggle,
            relief::animate,
            glow::animate,
            record::capture,
        )
            .chain(),
    )
    .add_systems(
        EguiPrimaryContextPass,
        (panel::draw, inspect::window).chain(),
    )
    .run();
    Ok(())
}

/// One run to show, and how the panel names it.
#[derive(Clone)]
pub struct Side {
    /// What it runs.
    pub experiment: Experiment,
    /// Its name in the panel.
    pub name: String,
}

/// The runs to show, left to right, until [`setup`] gives each its place.
#[derive(Resource)]
struct Sides(Vec<Side>);

/// Pixels of dark between two runs side by side.
const GAP: f32 = 24.0;

/// How bright the lamp on a tissue in a volume is, in lux: ten times the
/// plane's, since nothing in a volume glows.
const VOLUME_LAMP: f32 = 4500.0;

/// How bright the lamp is, in lux. Bright enough for the relief to read,
/// dim enough that the glow of a living cell still shows against it.
const LAMP: f32 = 450.0;

/// The camera, the lamp, and the surface the tissue is drawn on.
fn setup(
    mut commands: Commands,
    mut meshes: ResMut<Assets<Mesh>>,
    mut materials: ResMut<Assets<StandardMaterial>>,
    mut images: ResMut<Assets<Image>>,
    experiment: Res<Experiment>,
    sides: Res<Sides>,
    orbit: Res<orbit::Orbit>,
) {
    commands.spawn((
        Camera3d::default(),
        Camera {
            clear_color: ClearColorConfig::Custom(paint::BACKGROUND),
            ..default()
        },
        bevy::camera::Hdr,
        Tonemapping::AcesFitted,
        // Strong enough that a living cell glows into its membrane and the
        // vessel bleeds light into the tissue it feeds.
        Bloom {
            intensity: 0.3,
            ..Bloom::NATURAL
        },
        orbit.transform(),
    ));

    let (w, h) = (experiment.scenario.width, experiment.scenario.height);
    let size = w.max(h) as f32;

    // Low and to one side, so every dome throws a shadow across its
    // neighbour and the relief reads from any angle.
    commands.spawn((
        DirectionalLight {
            illuminance: LAMP,
            shadow_maps_enabled: true,
            color: Color::srgb(1.0, 0.95, 0.88),
            ..default()
        },
        CascadeShadowConfigBuilder {
            num_cascades: 2,
            maximum_distance: size * 4.0,
            first_cascade_far_bound: size * 1.6,
            ..default()
        }
        .build(),
        Transform::from_xyz(-size, size * 0.4, size * 0.25).looking_at(Vec3::ZERO, Vec3::Y),
    ));
    commands.insert_resource(GlobalAmbientLight {
        color: Color::srgb(0.45, 0.55, 1.0),
        brightness: 40.0,
        ..default()
    });
    // A tissue in a volume gives off no light of its own, as the plane's
    // glow does, and its cut faces the camera: a second lamp, from in front
    // and above, lights the cut without flattening the surface.
    if sides.0.iter().any(|s| s.experiment.scenario.depth > 1) {
        commands.spawn((
            DirectionalLight {
                illuminance: VOLUME_LAMP,
                shadow_maps_enabled: false,
                color: Color::srgb(1.0, 0.97, 0.92),
                ..default()
            },
            Transform::from_xyz(size * 0.35, size * 0.8, size).looking_at(Vec3::ZERO, Vec3::Y),
        ));
    }

    // Side by side along X, centred on the origin as a whole.
    let n = sides.0.len() as f32;
    let span = w as f32 + GAP;
    for (index, side) in sides.0.iter().enumerate() {
        let x = (index as f32 - (n - 1.0) / 2.0) * span;
        // A tissue in a volume is drawn as its voxels, cut open, rather
        // than painted onto a surface in relief.
        if side.experiment.scenario.depth > 1 {
            let mesh = meshes.add(volume::empty());
            commands.spawn((
                Mesh3d(mesh.clone()),
                MeshMaterial3d(materials.add(StandardMaterial {
                    base_color: Color::WHITE,
                    perceptual_roughness: 0.7,
                    reflectance: 0.2,
                    ..default()
                })),
                Transform::from_xyz(x, 0.0, 0.0),
                // Rebuilt as the tissue grows, past the bounds it was spawned
                // with.
                NoFrustumCulling,
                runner::Runner::new(side.experiment.clone(), side.name.clone(), index),
                volume::Volume::new(mesh),
            ));
            continue;
        }
        let canvas = images.add(paint::canvas(w, h));
        let glow = images.add(glow::image(w, h));
        let material = materials.add(StandardMaterial {
            base_color_texture: Some(canvas.clone()),
            emissive: LinearRgba::rgb(paint::GLOW, paint::GLOW, paint::GLOW),
            emissive_texture: Some(glow.clone()),
            perceptual_roughness: 0.75,
            reflectance: 0.15,
            ..default()
        });
        let surface = meshes.add(relief::surface(w, h));
        commands.spawn((
            Mesh3d(surface.clone()),
            MeshMaterial3d(material.clone()),
            Transform::from_xyz(x, 0.0, 0.0),
            // The surface rises and falls every frame; the bounds it was
            // spawned with would cull it at the wrong moment.
            NoFrustumCulling,
            runner::Runner::new(side.experiment.clone(), side.name.clone(), index),
            paint::Canvas {
                image: canvas,
                material: material.clone(),
                seen: None,
            },
            glow::Glow::new(glow, material, w, h),
            relief::Relief::new(surface, w, h),
        ));
        // A slab under each tissue, so it reads as a dish with an edge
        // rather than a sheet floating in the dark.
        commands.spawn((
            Mesh3d(meshes.add(Cuboid::new(w as f32 + 6.0, 4.0, h as f32 + 6.0))),
            MeshMaterial3d(materials.add(StandardMaterial {
                base_color: Color::srgb(0.02, 0.025, 0.04),
                perceptual_roughness: 0.3,
                ..default()
            })),
            Transform::from_xyz(x, -2.05, 0.0),
        ));
    }
}
