//! TOML simulation configuration.

use cellweave_core::{
    Angiogenesis, CellweaveError, CloneId, Cycle, Exposure, Immunity, NecroticFactor, NetworkSpec,
    OxygenSource, Perturbation, Seeding, StillMedium, Tracing, Waste,
};
use cellweave_engine::simulation::{DEFAULT_MAX_CELLS, DEFAULT_SEED, Lesion, Scenario};
use serde::{Deserialize, Serialize};
use std::path::Path;

/// Top-level simulation configuration (loaded from a `.toml` file).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SimConfig {
    /// Grid width in pixels.
    pub width: u32,
    /// Grid height in pixels.
    pub height: u32,
    /// Grid depth in voxels. Left out, one: a tissue in the plane, as every
    /// configuration was before the lattice had a depth.
    #[serde(default = "default_depth")]
    pub depth: u32,
    /// The most living cells the run lets divide, a guard against runaway
    /// growth. Left out, 2000, enough for anything in the plane; a tumour
    /// in a volume needs tens of thousands.
    #[serde(default = "default_max_cells")]
    pub max_cells: usize,
    /// Number of Monte Carlo steps to run.
    pub mcs: u64,
    /// CPM temperature.
    pub temperature: f64,
    /// How often to save a snapshot (every N MCS).
    pub snapshot_interval: u64,
    /// Output directory.
    pub output_dir: String,
    /// Where the oxygen comes from. Defaults to a bath when absent.
    #[serde(default)]
    pub oxygen_source: OxygenSource,
    /// What one consuming pixel takes up per unit time, as a fraction of the
    /// source level. Sets how deep tissue can be before it starves. It is a
    /// property of the cells, not of the geometry: the default is the value
    /// chapter 25 fixes on measured melanoma spheroids, at which a disc in a
    /// bath forms its core near a radius of 200 pixels and a cord around a
    /// vessel reaches about 69.
    #[serde(default = "default_oxygen_uptake")]
    pub oxygen_uptake: f64,
    /// File holding the protein network, relative to the configuration file.
    ///
    /// The hypothesis under test lives there, so trying another one is writing
    /// another file rather than editing and rebuilding the program. Left unset,
    /// the built-in RAS/ERK network is used, which is the same file compiled in.
    #[serde(default)]
    pub network: Option<String>,
    /// Probability that a daughter is born with one rate of its network
    /// changed, founding a clone. Zero, the default, makes every daughter an
    /// exact copy and leaves a run exactly as it was before mutation existed.
    #[serde(default)]
    pub mutation_rate: f64,
    /// Seed of the run's random generator. Left unset, the default seed, so
    /// that a configuration names one run unless asked for another.
    #[serde(default = "default_seed")]
    pub seed: u64,
    /// What the box holds at the start. Defaults to a single tumour cell.
    #[serde(default)]
    pub seeding: Seeding,
    /// A lethal stress the tissue is exposed to, coming in where oxygen does.
    /// Left out, there is none, and the run is the one it always was.
    #[serde(default)]
    pub exposure: Option<Exposure>,
    /// Clones whose founding mutation is drawn but not made, for a run that
    /// asks what would have happened without them. Usually set from the
    /// command line rather than written in a file.
    #[serde(default)]
    pub suppress: Vec<u32>,
    /// Every mutation founded before this step drawn but not made: the same
    /// history's luck without its mutant clones. Left out, none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub suppress_before: Option<u64>,
    /// Probability that a mutation rewires the network, gaining or losing a
    /// term, rather than scaling a rate. Zero, the default, leaves every run
    /// as it was.
    #[serde(default)]
    pub rewiring: f64,
    /// How long one lattice step stands for, in hours, when the
    /// configuration has been calibrated against a measured rate. Left out,
    /// steps are only steps. Read by nothing in the simulation: it converts
    /// what a run reports, and belongs to a configuration rather than to the
    /// program because each geometry runs its cells at its own pace.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hours_per_step: Option<f64>,
    /// An early tumour arising in a sheet at one step. Left out, there is
    /// none, and the run is the one it always was.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lesion: Option<LesionConfig>,
    /// Vessels that grow towards the tissue that calls for them. Left out,
    /// the vessel stays as it was laid, and the run is the one it always was.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub angiogenesis: Option<Angiogenesis>,
    /// Immune cells that come for the tumour. Left out, none do, and the run
    /// is the one it always was.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub immunity: Option<Immunity>,
    /// Every cell marked at one step and the clones the marks make written
    /// down as the run goes. Left out, nothing is marked, and the run is the
    /// one it always was.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tracing: Option<Tracing>,
    /// The share of a dead cell's volume its debris loses per step, broken
    /// down into fluid that leaves the tissue, as a spheroid's necrotic core
    /// loses mass. Left out, a dead cell loses a pixel only when a neighbour
    /// takes it, and the run is the one it always was.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub debris_loss: Option<f64>,
    /// Monte Carlo sweeps of the lattice each step; one when left out.
    #[serde(default = "default_sweeps_per_step")]
    pub sweeps_per_step: u32,
    /// A cell cycle that takes time, each cell drawing how long its own
    /// lasts and growing through it. Left out, a cell divides once it is big
    /// enough at a check, and the run is the one it always was.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cycle: Option<Cycle>,
    /// How far two pixels count as touching, for the contact energy, 1 to
    /// 3: across a face only when left out; in a volume 3 counts edges and
    /// corners too.
    #[serde(default = "default_contact_order")]
    pub contact_order: u8,
    /// A waste the living release and the bath washes away, read by each
    /// cell's network as its `waste` input. Left out, there is none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub waste: Option<Waste>,
    /// A factor the dead release and the bath washes away, read by each
    /// cell's network as its `necrotic_factor` input. Left out, there is
    /// none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub necrotic_factor: Option<NecroticFactor>,
    /// A perturbation of the cells' networks, coming in where oxygen does
    /// and read by each cell's network as its `perturbation` input. Left
    /// out, there is none, and the run is the one it always was.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub perturbation: Option<Perturbation>,
    /// A bath whose medium is still, so that the oxygen next to the tissue
    /// falls as the tissue takes up more. Left out, the medium is held at
    /// the source's level up to the tissue.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub still_medium: Option<StillMedium>,
}

/// A lesion as a configuration states it: its network by file name, where
/// and when.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LesionConfig {
    /// File holding the network its cells carry, relative to the
    /// configuration file, like the configuration's own network.
    pub network: String,
    /// The step it appears at.
    pub at: u64,
    /// Every living cell whose centre lies within this many pixels of the
    /// lesion's centre joins it.
    pub radius: f64,
    /// Where the lesion is centred, `[across, down]` in pixels; the centre
    /// of the box when left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub centre: Option<[f64; 2]>,
}

fn default_seed() -> u64 {
    DEFAULT_SEED
}

fn default_depth() -> u32 {
    1
}

fn default_max_cells() -> usize {
    DEFAULT_MAX_CELLS
}

fn default_sweeps_per_step() -> u32 {
    1
}

fn default_contact_order() -> u8 {
    1
}

/// The RAS/ERK network, compiled in so that the built-in hypothesis and one you
/// write go through exactly the same path.
pub const BUILT_IN_NETWORK: &str = include_str!("../../../examples/networks/ras-erk.toml");

/// The networks shipped under `examples/networks`, compiled in by file name,
/// so that a program built on cellweave carries them without the repository
/// beside it.
const SHIPPED_NETWORKS: [(&str, &str); 14] = [
    (
        "epithelium-no-pressing.toml",
        include_str!("../../../examples/networks/epithelium-no-pressing.toml"),
    ),
    (
        "epithelium.toml",
        include_str!("../../../examples/networks/epithelium.toml"),
    ),
    (
        "fuller-cell-perturbed.toml",
        include_str!("../../../examples/networks/fuller-cell-perturbed.toml"),
    ),
    (
        "fuller-cell.toml",
        include_str!("../../../examples/networks/fuller-cell.toml"),
    ),
    (
        "lesion-strong.toml",
        include_str!("../../../examples/networks/lesion-strong.toml"),
    ),
    (
        "lesion.toml",
        include_str!("../../../examples/networks/lesion.toml"),
    ),
    (
        "ras-erk-mutant.toml",
        include_str!("../../../examples/networks/ras-erk-mutant.toml"),
    ),
    (
        "ras-erk-necrotic.toml",
        include_str!("../../../examples/networks/ras-erk-necrotic.toml"),
    ),
    (
        "ras-erk-pdl1.toml",
        include_str!("../../../examples/networks/ras-erk-pdl1.toml"),
    ),
    (
        "ras-erk-silent.toml",
        include_str!("../../../examples/networks/ras-erk-silent.toml"),
    ),
    (
        "ras-erk-soft.toml",
        include_str!("../../../examples/networks/ras-erk-soft.toml"),
    ),
    (
        "ras-erk-waste.toml",
        include_str!("../../../examples/networks/ras-erk-waste.toml"),
    ),
    (
        "ras-erk.toml",
        include_str!("../../../examples/networks/ras-erk.toml"),
    ),
    (
        "stress-response.toml",
        include_str!("../../../examples/networks/stress-response.toml"),
    ),
];

/// A network shipped with cellweave, named by its file under
/// `examples/networks` without the extension, such as `fuller-cell`, read
/// with everything it extends from the copies compiled into the program.
///
/// # Errors
///
/// [`CellweaveError::Config`] when cellweave ships no network of that name,
/// or when one in its chain does not parse or extends itself round a loop.
///
/// # Examples
///
/// ```
/// # fn main() -> Result<(), cellweave_core::CellweaveError> {
/// let fuller = cellweave_io::shipped_network("fuller-cell")?;
/// assert!(fuller.nodes.iter().any(|n| n.name == "rb"));
/// # Ok(())
/// # }
/// ```
pub fn shipped_network(name: &str) -> Result<NetworkSpec, CellweaveError> {
    shipped_chain(&format!("{name}.toml"), &mut Vec::new())
}

/// A shipped network and everything it extends, youngest laid over oldest,
/// as [`load_network_chain`] reads files.
fn shipped_chain(file: &str, seen: &mut Vec<String>) -> Result<NetworkSpec, CellweaveError> {
    let looped = seen.iter().any(|f| f == file);
    seen.push(file.to_owned());
    if looped {
        return Err(CellweaveError::Config(format!(
            "a network extends itself round a loop: {}",
            seen.join(" -> ")
        )));
    }
    let text = SHIPPED_NETWORKS
        .iter()
        .find(|(f, _)| *f == file)
        .map(|(_, text)| *text)
        .ok_or_else(|| CellweaveError::Config(format!("cellweave ships no network {file}")))?;
    let spec = parse_network(text, file)?;
    match &spec.extends {
        None => Ok(spec),
        Some(parent) => {
            let base = shipped_chain(parent, seen)?;
            Ok(spec.merge_onto(base))
        }
    }
}

/// The uptake fixed on measured melanoma spheroids (chapter 25).
fn default_oxygen_uptake() -> f64 {
    0.00002
}

impl SimConfig {
    /// Load config from a TOML string.
    pub fn from_toml(s: &str) -> Result<Self, CellweaveError> {
        toml::from_str(s).map_err(|e| CellweaveError::Config(e.to_string()))
    }

    /// Load config from a file path.
    ///
    /// # Errors
    ///
    /// [`CellweaveError::Config`] when the file cannot be read or is not a
    /// configuration.
    pub fn from_file(path: &str) -> Result<Self, CellweaveError> {
        let s = std::fs::read_to_string(path)
            .map_err(|e| CellweaveError::Config(format!("{path}: {e}")))?;
        Self::from_toml(&s)
    }

    /// The simulation this configuration describes, under its seed, with any
    /// file it names, the lesion's network, read next to the configuration
    /// at `config_path`.
    ///
    /// # Errors
    ///
    /// [`CellweaveError::Config`] when the lesion's network cannot be read or
    /// is not a network.
    pub fn scenario(&self, config_path: Option<&str>) -> Result<Scenario, CellweaveError> {
        let lesion = match &self.lesion {
            None => None,
            Some(l) => Some(Lesion {
                spec: load_network_chain(&resolve(&l.network, config_path), &mut Vec::new())?,
                at: l.at,
                radius: l.radius,
                centre: l.centre.map(|[x, y]| (x, y)),
            }),
        };
        Ok(Scenario {
            width: self.width,
            height: self.height,
            depth: self.depth,
            max_cells: self.max_cells,
            temperature: self.temperature,
            oxygen_source: self.oxygen_source,
            oxygen_uptake: self.oxygen_uptake,
            seed: self.seed,
            mutation_rate: self.mutation_rate,
            suppress: self.suppress.iter().copied().map(CloneId).collect(),
            suppress_before: self.suppress_before,
            rewiring: self.rewiring,
            seeding: self.seeding,
            exposure: self.exposure,
            lesion,
            revert: None,
            angiogenesis: self.angiogenesis,
            immunity: self.immunity,
            tracing: self.tracing,
            debris_loss: self.debris_loss,
            sweeps_per_step: self.sweeps_per_step,
            cycle: self.cycle,
            contact_order: self.contact_order,
            waste: self.waste,
            necrotic_factor: self.necrotic_factor,
            perturbation: self.perturbation,
            still_medium: self.still_medium,
        })
    }

    /// How long `steps` lattice steps stand for, in days, at the stated
    /// hours per step, or `None` when the configuration states none.
    ///
    /// # Errors
    ///
    /// [`CellweaveError::Config`] when the hours per step are not a positive
    /// number.
    pub fn days(&self, steps: u64) -> Result<Option<f64>, CellweaveError> {
        match self.hours_per_step {
            None => Ok(None),
            Some(h) if h.is_finite() && h > 0.0 => Ok(Some(steps as f64 * h / 24.0)),
            Some(h) => Err(CellweaveError::Config(format!(
                "hours_per_step is {h}; a step has to stand for some positive time"
            ))),
        }
    }

    /// The network this configuration asks for.
    ///
    /// `network` is resolved next to the configuration file, so a pair of files
    /// can be moved together. Left unset, the built-in RAS/ERK network is read
    /// from the copy compiled into the program.
    ///
    /// # Errors
    ///
    /// [`CellweaveError::Config`] when the file cannot be read or is not a
    /// network.
    pub fn load_network(&self, config_path: Option<&str>) -> Result<NetworkSpec, CellweaveError> {
        match &self.network {
            None => parse_network(BUILT_IN_NETWORK, "the built-in network"),
            Some(name) => load_network_chain(&resolve(name, config_path), &mut Vec::new()),
        }
    }
}

/// A file a configuration names, next to the configuration when its path is
/// known.
fn resolve(name: &str, config_path: Option<&str>) -> std::path::PathBuf {
    match config_path.and_then(|c| Path::new(c).parent()) {
        Some(dir) => dir.join(name),
        None => Path::new(name).to_path_buf(),
    }
}

/// Parse one network file, saying which one when it does not parse.
fn parse_network(text: &str, which: &str) -> Result<NetworkSpec, CellweaveError> {
    toml::from_str(text)
        .map_err(|e| CellweaveError::Config(format!("{which} is not a network: {e}")))
}

/// Read a network and everything it extends, youngest laid over oldest.
///
/// `seen` is the chain so far, which is what turns a file that extends itself,
/// directly or round a loop, into an error naming the loop rather than a stack
/// overflow.
fn load_network_chain(
    path: &std::path::Path,
    seen: &mut Vec<std::path::PathBuf>,
) -> Result<NetworkSpec, CellweaveError> {
    let here = path.canonicalize().unwrap_or_else(|_| path.to_path_buf());
    if seen.contains(&here) {
        let mut chain: Vec<String> = seen.iter().map(|p| p.display().to_string()).collect();
        chain.push(here.display().to_string());
        return Err(CellweaveError::Config(format!(
            "a network extends itself round a loop: {}",
            chain.join(" -> ")
        )));
    }
    seen.push(here);

    let text = std::fs::read_to_string(path).map_err(|e| {
        CellweaveError::Config(format!("reading the network {}: {e}", path.display()))
    })?;
    let spec = parse_network(&text, &path.display().to_string())?;

    match &spec.extends {
        None => Ok(spec),
        Some(parent) => {
            let parent_path = match path.parent() {
                Some(dir) => dir.join(parent),
                None => Path::new(parent).to_path_buf(),
            };
            let base = load_network_chain(&parent_path, seen)?;
            Ok(spec.merge_onto(base))
        }
    }
}

impl Default for SimConfig {
    fn default() -> Self {
        Self {
            width: 200,
            height: 200,
            depth: default_depth(),
            max_cells: default_max_cells(),
            mcs: 1000,
            temperature: 10.0,
            snapshot_interval: 100,
            output_dir: "output".to_string(),
            oxygen_source: OxygenSource::Bath,
            oxygen_uptake: default_oxygen_uptake(),
            network: None,
            mutation_rate: 0.0,
            seed: DEFAULT_SEED,
            seeding: Seeding::Single,
            exposure: None,
            suppress: Vec::new(),
            suppress_before: None,
            rewiring: 0.0,
            hours_per_step: None,
            lesion: None,
            angiogenesis: None,
            immunity: None,
            tracing: None,
            debris_loss: None,
            sweeps_per_step: default_sweeps_per_step(),
            cycle: None,
            contact_order: default_contact_order(),
            waste: None,
            necrotic_factor: None,
            perturbation: None,
            still_medium: None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn networks_dir() -> std::path::PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/networks")
    }

    #[test]
    fn every_network_in_the_examples_is_shipped() {
        let mut on_disk: Vec<String> = std::fs::read_dir(networks_dir())
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|f| f.ends_with(".toml"))
            .collect();
        on_disk.sort();
        let shipped: Vec<&str> = SHIPPED_NETWORKS.iter().map(|(f, _)| *f).collect();
        assert_eq!(on_disk, shipped);
    }

    #[test]
    fn a_shipped_network_is_the_one_read_from_its_file() {
        for (file, _) in SHIPPED_NETWORKS {
            let name = file.trim_end_matches(".toml");
            let from_file =
                load_network_chain(&networks_dir().join(file), &mut Vec::new()).unwrap();
            assert_eq!(shipped_network(name).unwrap(), from_file, "{name}");
        }
    }

    #[test]
    fn a_network_cellweave_does_not_ship_is_named_in_the_error() {
        let e = shipped_network("no-such-cell").unwrap_err().to_string();
        assert!(e.contains("no-such-cell"), "{e}");
    }

    #[test]
    fn a_calibrated_step_converts_to_days_and_an_uncalibrated_one_does_not() {
        let mut cfg = SimConfig::default();
        assert_eq!(cfg.days(6000).unwrap(), None);
        cfg.hours_per_step = Some(0.6);
        assert!((cfg.days(6000).unwrap().unwrap() - 150.0).abs() < 1e-9);
        for h in [0.0, -1.0, f64::NAN] {
            cfg.hours_per_step = Some(h);
            assert!(cfg.days(10).is_err(), "{h}");
        }
    }

    #[test]
    fn roundtrip_toml() {
        let cfg = SimConfig::default();
        let s = toml::to_string(&cfg).unwrap();
        let cfg2 = SimConfig::from_toml(&s).unwrap();
        assert_eq!(cfg.width, cfg2.width);
        assert_eq!(cfg.mcs, cfg2.mcs);
        assert_eq!(cfg2.oxygen_source, OxygenSource::Bath);
    }

    #[test]
    fn a_config_without_a_source_gets_the_bath() {
        // Every config written before the vessel existed keeps meaning what
        // it meant.
        let cfg = SimConfig::from_toml(
            "width = 50\nheight = 50\nmcs = 10\ntemperature = 10.0\nsnapshot_interval = 5\noutput_dir = \"o\"\n",
        )
        .unwrap();
        assert_eq!(cfg.oxygen_source, OxygenSource::Bath);
        assert_eq!(
            cfg.scenario(None).unwrap().seed,
            DEFAULT_SEED,
            "a config that names no seed is the run it always was"
        );
    }

    #[test]
    fn a_config_can_name_its_seed() {
        let cfg = SimConfig::from_toml(
            "width = 50\nheight = 50\nmcs = 10\ntemperature = 10.0\nsnapshot_interval = 5\noutput_dir = \"o\"\nseed = 7\n",
        )
        .unwrap();
        assert_eq!(cfg.scenario(None).unwrap().seed, 7);
    }

    #[test]
    fn a_capillary_is_a_table_with_a_radius() {
        let cfg = SimConfig::from_toml(
            "width = 50\nheight = 50\nmcs = 10\ntemperature = 10.0\nsnapshot_interval = 5\noutput_dir = \"o\"\n\n[oxygen_source]\nkind = \"capillary\"\nradius = 3\n",
        )
        .unwrap();
        assert_eq!(cfg.oxygen_source, OxygenSource::Capillary { radius: 3 });
        assert!(cfg.oxygen_source.is_vessel());
    }

    #[test]
    fn a_vessel_is_a_table_with_a_radius() {
        let cfg = SimConfig::from_toml(
            "width = 50\nheight = 50\nmcs = 10\ntemperature = 10.0\nsnapshot_interval = 5\noutput_dir = \"o\"\n\n[oxygen_source]\nkind = \"vessel\"\nradius = 6\n",
        )
        .unwrap();
        assert_eq!(cfg.oxygen_source, OxygenSource::Vessel { radius: 6 });
        assert_eq!(
            cfg.oxygen_uptake, 0.00002,
            "uptake keeps its default when absent"
        );
    }

    #[test]
    fn a_configuration_is_a_plane_unless_it_says_how_deep() {
        let plane = SimConfig::from_toml(
            "width = 50\nheight = 50\nmcs = 10\ntemperature = 10.0\nsnapshot_interval = 5\noutput_dir = \"o\"\n",
        )
        .unwrap();
        assert_eq!((plane.depth, plane.max_cells), (1, DEFAULT_MAX_CELLS));
        let volume = SimConfig::from_toml(
            "width = 50\nheight = 50\ndepth = 40\nmax_cells = 90000\nmcs = 10\ntemperature = 10.0\nsnapshot_interval = 5\noutput_dir = \"o\"\n",
        )
        .unwrap();
        let scenario = volume.scenario(None).unwrap();
        assert_eq!((scenario.depth, scenario.max_cells), (40, 90_000));
    }

    #[test]
    fn debris_loss_extra_sweeps_and_a_wider_contact_are_left_out_unless_stated() {
        let base = "width = 50\nheight = 50\nmcs = 10\ntemperature = 10.0\nsnapshot_interval = 5\noutput_dir = \"o\"\n";
        assert_eq!(SimConfig::from_toml(base).unwrap().debris_loss, None);
        let lossy = SimConfig::from_toml(&format!("{base}debris_loss = 0.01\n")).unwrap();
        assert_eq!(lossy.scenario(None).unwrap().debris_loss, Some(0.01));
        assert_eq!(lossy.scenario(None).unwrap().sweeps_per_step, 1);
        let swept = SimConfig::from_toml(&format!("{base}sweeps_per_step = 4\n")).unwrap();
        assert_eq!(swept.scenario(None).unwrap().sweeps_per_step, 4);
        assert_eq!(lossy.scenario(None).unwrap().contact_order, 1);
        let wide = SimConfig::from_toml(&format!("{base}contact_order = 3\n")).unwrap();
        assert_eq!(wide.scenario(None).unwrap().contact_order, 3);
    }

    #[test]
    fn a_cycle_of_its_own_is_left_out_unless_stated() {
        let base = "width = 50\nheight = 50\nmcs = 10\ntemperature = 10.0\nsnapshot_interval = 5\noutput_dir = \"o\"\n";
        assert_eq!(
            SimConfig::from_toml(base)
                .unwrap()
                .scenario(None)
                .unwrap()
                .cycle,
            None
        );
        let cycled =
            SimConfig::from_toml(&format!("{base}[cycle]\nmedian = 20.0\nspread = 0.3\n")).unwrap();
        assert_eq!(
            cycled.scenario(None).unwrap().cycle,
            Some(Cycle {
                median: 20.0,
                spread: 0.3
            })
        );
    }

    #[test]
    fn the_built_in_network_is_a_network() {
        let spec = SimConfig::default().load_network(None).unwrap();
        assert_eq!(spec.nodes.len(), 5);
        assert_eq!(
            spec.roles.expect("the built-in network has roles").survival,
            "bcl2"
        );
    }

    #[test]
    fn a_network_file_is_found_next_to_the_configuration() {
        let dir = std::env::temp_dir().join(format!("cellweave-net-{}", std::process::id()));
        std::fs::create_dir_all(dir.join("nets")).unwrap();
        std::fs::write(
            dir.join("nets").join("tiny.toml"),
            concat!(
                "[[nodes]]\nname = \"a\"\ninitial = 0.1\n\n",
                "[roles]\ngrowth = \"a\"\nsurvival = \"a\"\nhypoxia_response = \"a\"\n\n",
                "[mechanics]\ngrowth_coefficient = 1.0\nlambda_volume = 1.0\n",
            ),
        )
        .unwrap();
        let cfg_path = dir.join("sim.toml");
        std::fs::write(&cfg_path, "").unwrap();

        let cfg = SimConfig {
            network: Some("nets/tiny.toml".into()),
            ..SimConfig::default()
        };
        let spec = cfg
            .load_network(cfg_path.to_str())
            .expect("resolved next to the configuration");

        assert_eq!(spec.nodes.len(), 1);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_missing_network_file_is_reported_with_its_path() {
        let cfg = SimConfig {
            network: Some("nowhere/at/all.toml".into()),
            ..SimConfig::default()
        };

        let Err(CellweaveError::Config(message)) = cfg.load_network(None) else {
            panic!("a missing network must be refused");
        };
        assert!(message.contains("nowhere/at/all.toml"), "{message}");
    }

    /// A directory with network files in it, unique per test.
    fn nets(tag: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("cellweave-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    const BASE: &str = concat!(
        "[[nodes]]\nname = \"a\"\ninitial = 0.1\n",
        "terms = [ { kind = \"decays\", rate = 0.5 } ]\n\n",
        "[[nodes]]\nname = \"b\"\ninitial = 0.2\n\n",
        "[roles]\ngrowth = \"a\"\nsurvival = \"b\"\nhypoxia_response = \"b\"\n\n",
        "[mechanics]\ngrowth_coefficient = 1.0\nlambda_volume = 2.0\n",
    );

    fn loaded(dir: &std::path::Path, name: &str) -> NetworkSpec {
        let cfg = SimConfig {
            network: Some(name.to_owned()),
            ..SimConfig::default()
        };
        cfg.load_network(dir.join("sim.toml").to_str()).unwrap()
    }

    #[test]
    fn extending_replaces_a_node_whole_and_inherits_the_rest() {
        let dir = nets("extends");
        std::fs::write(dir.join("base.toml"), BASE).unwrap();
        std::fs::write(
            dir.join("child.toml"),
            concat!(
                "extends = \"base.toml\"\n\n",
                "[[nodes]]\nname = \"a\"\ninitial = 0.9\nterms = []\n",
            ),
        )
        .unwrap();

        let spec = loaded(&dir, "child.toml");

        assert_eq!(spec.nodes.len(), 2, "no node was added or lost");
        let a = &spec.nodes[0];
        assert_eq!(a.name, "a");
        assert_eq!(a.initial, 0.9, "the child's node won");
        assert!(
            a.terms.is_empty(),
            "replaced whole, so the base's term is gone"
        );
        assert_eq!(
            spec.nodes[1].initial, 0.2,
            "the untouched node came through"
        );
        assert_eq!(spec.roles.unwrap().survival, "b", "roles were inherited");
        assert_eq!(
            spec.mechanics.unwrap().lambda_volume,
            2.0,
            "so was mechanics"
        );
        assert_eq!(spec.extends, None, "the chain is resolved, not carried");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_new_node_is_appended_after_the_ones_it_inherits() {
        let dir = nets("append");
        std::fs::write(dir.join("base.toml"), BASE).unwrap();
        std::fs::write(
            dir.join("child.toml"),
            concat!(
                "extends = \"base.toml\"\n\n",
                "[[nodes]]\nname = \"c\"\ninitial = 0.3\n",
            ),
        )
        .unwrap();

        let spec = loaded(&dir, "child.toml");

        let names: Vec<&str> = spec.nodes.iter().map(|n| n.name.as_str()).collect();
        assert_eq!(
            names,
            ["a", "b", "c"],
            "the base's order, then the addition"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_chain_of_three_is_laid_youngest_over_oldest() {
        let dir = nets("chain");
        std::fs::write(dir.join("base.toml"), BASE).unwrap();
        std::fs::write(
            dir.join("middle.toml"),
            "extends = \"base.toml\"\n\n[[nodes]]\nname = \"a\"\ninitial = 0.5\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("top.toml"),
            "extends = \"middle.toml\"\n\n[[nodes]]\nname = \"b\"\ninitial = 0.7\n",
        )
        .unwrap();

        let spec = loaded(&dir, "top.toml");

        assert_eq!(spec.nodes[0].initial, 0.5, "the middle's override survived");
        assert_eq!(spec.nodes[1].initial, 0.7, "and the top's");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_network_that_extends_itself_round_a_loop_is_refused() {
        let dir = nets("loop");
        std::fs::write(dir.join("one.toml"), "extends = \"two.toml\"\n").unwrap();
        std::fs::write(dir.join("two.toml"), "extends = \"one.toml\"\n").unwrap();

        let cfg = SimConfig {
            network: Some("one.toml".into()),
            ..SimConfig::default()
        };
        let Err(CellweaveError::Config(message)) = cfg.load_network(dir.join("sim.toml").to_str())
        else {
            panic!("a loop must be refused");
        };
        assert!(message.contains("loop"), "{message}");
        assert!(
            message.contains("one.toml") && message.contains("two.toml"),
            "{message}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_network_that_sets_a_contact_energy_is_refused() {
        // Nothing reads a contact energy from a network: the lattice's come
        // from the kinds of the cells.
        let dir = nets("contact");
        std::fs::write(dir.join("base.toml"), BASE).unwrap();
        std::fs::write(
            dir.join("sticky.toml"),
            concat!(
                "extends = \"base.toml\"\n\n",
                "[mechanics]\ngrowth_coefficient = 1.0\nlambda_volume = 2.0\n",
                "j_medium = 16.0\n",
            ),
        )
        .unwrap();

        let cfg = SimConfig {
            network: Some("sticky.toml".into()),
            ..SimConfig::default()
        };
        let Err(CellweaveError::Config(message)) = cfg.load_network(dir.join("sim.toml").to_str())
        else {
            panic!("a contact energy in a network must be refused");
        };
        assert!(message.contains("j_medium"), "{message}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_network_with_no_roles_and_nothing_to_inherit_them_from_is_refused_at_compile_time() {
        // The file parses; it is the engine that refuses it, since a network
        // without roles cannot be asked anything. Checked here because that is
        // where a mistyped `extends` would land you.
        let dir = nets("noroles");
        std::fs::write(dir.join("lonely.toml"), "[[nodes]]\nname = \"a\"\n").unwrap();

        let spec = loaded(&dir, "lonely.toml");

        assert_eq!(spec.roles, None);
        assert_eq!(spec.mechanics, None);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn the_mutant_that_ships_is_five_lines_over_the_network_it_changes() {
        // The point of extending: a hypothesis should be the lines that state
        // it. This reads the two files that ship and checks the mutant differs
        // from the base in exactly one node.
        let cfg = SimConfig {
            network: Some("networks/ras-erk-mutant.toml".into()),
            ..SimConfig::default()
        };
        // Tests run from the crate's directory, so reach the repository root.
        let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../examples/sim.toml");
        let mutant = cfg.load_network(Some(root)).unwrap();
        let base = SimConfig::default().load_network(None).unwrap();

        assert_eq!(mutant.nodes.len(), base.nodes.len());
        let differing: Vec<&str> = mutant
            .nodes
            .iter()
            .zip(&base.nodes)
            .filter(|(m, b)| m != b)
            .map(|(m, _)| m.name.as_str())
            .collect();
        assert_eq!(differing, ["ras"], "only RAS should differ");
        assert_eq!(mutant.roles, base.roles);
        assert_eq!(mutant.mechanics, base.mechanics);
    }
}
