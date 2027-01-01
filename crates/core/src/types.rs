//! Domain newtypes and value types.

use serde::{Deserialize, Serialize};

// ── Identity ──────────────────────────────────────────────────────────────────

/// Unique identifier for a cell.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct CellId(pub u32);

/// Identifier of a clone: every cell descended from one founder with no
/// mutation in between. The first cell founds clone 0, and each mutation
/// founds the next.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub struct CloneId(pub u32);

// ── Physical quantities ───────────────────────────────────────────────────────

/// Protein concentration (arbitrary units, normalized 0-1 unless stated).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct Concentration(pub f64);

/// CPM Hamiltonian energy (dimensionless).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct Energy(pub f64);

/// Simulation time step (Monte Carlo steps for CPM, seconds for ODE/PDE).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct TimeStep(pub f64);

/// Volume in lattice pixels.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub struct Volume(pub u32);

// ── Grid coordinates ──────────────────────────────────────────────────────────

/// 2D lattice position.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Pos2 {
    /// Horizontal coordinate.
    pub x: u32,
    /// Vertical coordinate.
    pub y: u32,
}

/// 3D lattice position: a voxel, `z` counting slices.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Pos3 {
    /// Horizontal coordinate.
    pub x: u32,
    /// Vertical coordinate.
    pub y: u32,
    /// Depth coordinate: the slice.
    pub z: u32,
}

// ── Cell types ────────────────────────────────────────────────────────────────

/// Biological type of a cell, determines CPM energy parameters.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum CellKind {
    /// No cell: the background medium.
    Medium,
    /// Actively proliferating tumor cell.
    Tumor,
    /// Surrounding healthy tissue.
    Normal,
    /// Dead cell due to hypoxia or apoptosis.
    Necrotic,
    /// A cell that has committed to differentiate and is leaving the layer it
    /// divided in: in an epithelium, moving up out of the basal layer.
    Differentiated,
    /// A cell that has started its own programmed death, apoptosis, and is
    /// breaking up into fragments its neighbours clear.
    Apoptotic,
    /// A cytotoxic immune cell, a killer T cell: it arrives through a vessel
    /// carrying blood, climbs the chemokine tumour cells secrete, and kills
    /// the tumour cells it touches. It carries no network.
    Immune,
}

// ── Geometry ──────────────────────────────────────────────────────────────────

/// A lethal stress the tissue is exposed to: an abstract agent that comes in
/// from wherever oxygen does, spreads between the cells, is taken up by them,
/// and raises in each cell whatever its network says it raises.
///
/// It stands for nothing in particular. What the model can say about it is
/// how a population that varies, in a space where the stress does not reach
/// everyone equally, responds to being exposed to it.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Exposure {
    /// Level held at the source while exposure is on, as a fraction of the
    /// most the network files are written for.
    pub intensity: f64,
    /// What one living pixel takes up per unit time, as a fraction of the
    /// level at the source. The higher, the shorter the distance the stress
    /// reaches into the tissue.
    pub uptake: f64,
    /// First lattice step of exposure.
    pub start: u64,
    /// When exposure is on, from `start` on.
    pub schedule: Schedule,
}

/// A perturbation of the cells' networks: an abstract agent that comes in
/// from wherever oxygen does, spreads between the cells, is taken up by them,
/// and reaches each cell's network as its `perturbation` input. What it does
/// there is the network's to say: the file names the node it holds back.
///
/// It stands for nothing in particular, as the lethal stress does. Where the
/// stress damages a cell, a perturbation presses on one protein, as a
/// knockdown does in a culture dish. What the model can say about it is how a
/// population that varies responds to a pressure that is kept up, or let go
/// of whenever the population falls.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Perturbation {
    /// Level held at the source while the perturbation is on, as a fraction
    /// of the most the network files are written for.
    pub intensity: f64,
    /// What one living pixel takes up per unit time, as a fraction of the
    /// level at the source. The higher, the shorter the distance the
    /// perturbation reaches into the tissue.
    pub uptake: f64,
    /// First lattice step it can be on.
    pub start: u64,
    /// When it is on, from `start` on.
    pub pacing: Pacing,
}

/// When a perturbation is on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "kind")]
pub enum Pacing {
    /// On at every step from the start.
    Continuous,
    /// On for `on` steps, off for `off`, over and over.
    Periodic {
        /// Steps on, in each cycle.
        on: u64,
        /// Steps off, in each cycle.
        off: u64,
    },
    /// Paced by the population it presses on: switched on when the living
    /// cells number `above` or more, off when they have fallen to `below`
    /// or fewer, and left as it is in between.
    Tracked {
        /// Living cells at or above which it is switched on.
        above: usize,
        /// Living cells at or below which it is switched off.
        below: usize,
    },
}

impl Perturbation {
    /// Whether the perturbation is on at lattice step `mcs`, given whether
    /// it was on at the step before and how many cells are alive.
    ///
    /// Before `start` it is off. A tracked perturbation is the only pacing
    /// that reads the population, and the only one with a memory: between
    /// its two bounds it stays as it was.
    pub fn is_on(&self, mcs: u64, was_on: bool, living: usize) -> bool {
        if mcs < self.start {
            return false;
        }
        match self.pacing {
            Pacing::Continuous => true,
            Pacing::Periodic { on, off } => (mcs - self.start) % (on + off).max(1) < on,
            Pacing::Tracked { above, below } => {
                if living >= above {
                    true
                } else if living <= below {
                    false
                } else {
                    was_on
                }
            }
        }
    }
}

/// Vessels that grow towards the tissue that calls for them.
///
/// Living cells secrete their angiogenic node's level into a VEGF field that
/// diffuses and decays. Where the field at a vessel's wall is high enough,
/// the wall sends out a sprout, whose tip climbs the field's gradient and
/// lays new vessel behind it, held at full oxygen like the vessel it came
/// from. Growing vessels draw nothing from the run's generator.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Angiogenesis {
    /// VEGF level a wall has to read to sprout, and a tip to keep going, in
    /// units of the angiogenic node: a cell surrounded by cells like itself
    /// reads its own level.
    pub threshold: f64,
    /// Pixels a tip advances per lattice step.
    pub speed: f64,
    /// Distance over which VEGF falls by a factor of e away from where it is
    /// secreted, in pixels. It sets how far a cell's call carries, and so
    /// how much of what it calls for goes to its neighbours.
    pub reach: f64,
    /// When a new vessel starts carrying blood. Left out, at once.
    #[serde(default)]
    pub perfusion: Perfusion,
    /// Steps a sprout may go without carrying blood, from the step it
    /// started, before it regresses: its vessel is taken back and the
    /// tissue may fill where it was, and so is every sprout grown from it.
    /// Left out, never: a blind end stays for good.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub regress_after: Option<u64>,
    /// With blood flowing as pressure drives it, the flow, as a share of what
    /// the capillary alone carries, at which a vessel delivers half of what
    /// it would at full flow, of oxygen and of anything else blood brings.
    /// Left out, every vessel carrying blood delivers in full.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub half_delivery_flow: Option<f64>,
    /// With blood flowing as pressure drives it and `regress_after`, the
    /// flow, as a share of what the capillary alone carries, below which a
    /// sprout counts as dry: it regresses `regress_after` steps after its
    /// flow fell below it, as segments carrying little blood are pruned.
    /// Left out, only a sprout carrying no blood at all regresses.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub prune_below: Option<f64>,
    /// What becomes of the cells in the way of a growing vessel. Left out,
    /// they are crushed.
    #[serde(default)]
    pub in_the_way: InTheWay,
}

/// What becomes of the cells in the way of a growing vessel.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InTheWay {
    /// The vessel takes their pixels, and a cell left with none dies.
    #[default]
    Crushed,
    /// The vessel pushes them aside, and every cell keeps its size: what
    /// lies in its way is shoved outward, cell after cell, into the first
    /// free pixel beyond. Where nothing is free before another vessel or the
    /// edge of the box, the pixel is taken as when crushed.
    Pushed,
}

/// Cytotoxic immune cells that come for the tumour.
///
/// They arrive through vessels carrying blood, one at a time, climb the
/// gradient of a chemokine every living tumour cell secretes, and kill the
/// tumour cells they touch, each a limited number of times and for a limited
/// time. Arrivals and kills are drawn from the run's generator, and only when
/// a scenario has immunity, so every run without it draws what it always did.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Immunity {
    /// The step immune cells start to arrive at: an immune response takes
    /// time to start, and a tumour of one cell is not yet one to answer.
    pub from: u64,
    /// Chance per step that one immune cell arrives, through a vessel wall
    /// carrying blood.
    pub arrival: f64,
    /// Chance per step that an immune cell touching a tumour cell kills it:
    /// the tumour cell starts apoptosis.
    pub kill: f64,
    /// How many tumour cells one immune cell can kill before it is
    /// exhausted and dies.
    pub kills: u32,
    /// Steps an immune cell lives, if it is not exhausted first.
    pub lifetime: u64,
    /// How strongly an immune cell is pulled up the chemokine's gradient:
    /// what extending one pixel up a difference of one in the chemokine
    /// saves in energy.
    pub chemotaxis: f64,
    /// Distance over which the chemokine falls by a factor of e away from
    /// where it is secreted, in pixels.
    pub reach: f64,
}

/// Every cell marked at one step, the way a lineage tracing experiment marks
/// basal cells once the tissue is at steady state, and the clones the marks
/// make followed from then on.
///
/// A mark is inherited at division, so the cells carrying one are the
/// descendants of one cell marked at `at`. Marking draws nothing from the
/// run's generator, so a traced run is the run without tracing, step for
/// step.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct Tracing {
    /// The step every cell is marked at, before anything else in that step.
    pub at: u64,
    /// Every how many steps after `at` the size of each marked clone is
    /// written down.
    pub every: u64,
}

/// A cell cycle that takes time: each cell, when it is born, draws how many
/// steps its cycle lasts, grows through it from half of what its network
/// asks it to be to all of it, and divides only once they have passed and it
/// has grown enough.
///
/// Durations are drawn from a log-normal distribution, the shape measured
/// cycle times have, independently for each cell. Without one, a cell
/// divides as soon as it is big enough at a check, and every cell of a
/// tissue grown from one cell is checked at the same steps.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Cycle {
    /// The median duration of a cycle, in steps.
    pub median: f64,
    /// How much durations vary from cell to cell: the standard deviation of
    /// their natural logarithm.
    pub spread: f64,
}

/// A waste that living cells release and that holds them out of their
/// cycle, Greenspan's inhibitor: every living cell releases it at the same
/// rate, it diffuses as oxygen does, and the bath washes it away, so that it
/// is highest where the tissue is deepest. What a cell does with it is its
/// network's to say, through the `waste` input.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Waste {
    /// What a living cell's pixel releases each step, in the units its
    /// network reads it in.
    pub production: f64,
}

/// A factor that dead cells release and that stops and kills the living
/// around them. Extracts of spheroids with extensive necrosis stop cells in
/// culture from growing and kill them, and the activity is found in the
/// medium the spheroids grew in, so that it diffuses out through the
/// spheroid (Freyer, Cancer Research, 1988). Every pixel of a necrotic cell
/// releases it at the same rate, it diffuses as the waste does, and the bath
/// washes it away: it is highest in the dead core and reaches the living
/// from there. What a cell does with it is its network's to say, through the
/// `necrotic_factor` input. Not tumour necrosis factor, which is a cytokine.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct NecroticFactor {
    /// What a dead cell's pixel releases each step, in the units its
    /// network reads it in.
    pub production: f64,
    /// For how many steps after the one it died at a dead cell releases it:
    /// Jiang and colleagues (Biophysical Journal, 2005) had a necrotic cell
    /// release theirs for the 24 hours after it died. `None`, for as long as
    /// the cell is there.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub release_for: Option<u64>,
}

/// A bath whose medium is still, so that oxygen reaches the tissue's surface
/// only by diffusing through it. Around a spheroid in a well, the medium next
/// to its surface is depleted of oxygen, and the more so the larger the
/// spheroid: measured with microelectrodes, the oxygen at the surface falls
/// with the spheroid's diameter even in medium that flows (Mueller-Klieser
/// and Sutherland, British Journal of Cancer, 1982). Held at the source's
/// level far away, a still medium around a ball of radius $R$ that consumes
/// $F$ in all sits at its surface at
/// $1 - F / (4 \pi D R)$, $D$ the oxygen's diffusion in the medium.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct StillMedium {
    /// How fast oxygen diffuses in the medium, in the units of the
    /// tissue's own, 0.2 a step: its molecular diffusion where the medium
    /// is truly still, more where it moves, a slow convection carrying
    /// oxygen to the surface as a faster diffusion would.
    pub diffusion: f64,
}

/// When a new vessel starts carrying blood, and with it oxygen.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Perfusion {
    /// From its first pixel, as if blood followed the tip.
    #[default]
    AtOnce,
    /// Once its tip has joined another vessel, closing a loop blood can flow
    /// round. Until then a sprout is a blind end and carries nothing.
    OnJoining,
    /// Wherever pressure drives it. Blood enters the capillary at its left
    /// end and leaves at its right, and runs through every vessel with a
    /// difference of pressure across it, as Poiseuille's law shares it out.
    /// A blind end carries nothing, and neither does a loop closed on a
    /// blind end. Needs a capillary.
    Flow,
}

/// When an exposure is on.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "kind")]
pub enum Schedule {
    /// On at every step from the start.
    Continuous,
    /// On for `on` steps, off for `off`, over and over.
    Periodic {
        /// Steps on, in each cycle.
        on: u64,
        /// Steps off, in each cycle.
        off: u64,
    },
}

impl Exposure {
    /// The level held at the source at lattice step `mcs`: the intensity
    /// while exposure is on, zero otherwise.
    pub fn level_at(&self, mcs: u64) -> f64 {
        if mcs < self.start {
            return 0.0;
        }
        let on = match self.schedule {
            Schedule::Continuous => true,
            Schedule::Periodic { on, off } => (mcs - self.start) % (on + off).max(1) < on,
        };
        if on { self.intensity } else { 0.0 }
    }
}

/// What the box holds at the start.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "kind")]
pub enum Seeding {
    /// One cell, placed where the oxygen source says: a tumour grown from a
    /// single cell.
    #[default]
    Single,
    /// The whole box tiled with square cells of normal tissue, each the
    /// founder of its own clone: an epithelium whose cells are all labelled at
    /// the start, as in a lineage tracing experiment.
    Sheet {
        /// Side of each square cell, in pixels.
        side: u32,
    },
}

/// Where the oxygen comes from, which is also what shape the tissue takes.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "kind")]
pub enum OxygenSource {
    /// A bath at the edge of the box, held against the surface of the tissue.
    /// One cell is seeded at the centre and grows into a spheroid, which
    /// starves from the inside once large enough. The run stops when the
    /// tissue touches the edge of the box.
    #[default]
    Bath,
    /// A vessel at the centre, held at full oxygen, that cells cannot enter.
    /// One cell is seeded against its wall and the tissue grows around it out
    /// to the depth diffusion can feed: a tumour cord. With dead cells resorbed,
    /// the cord keeps a steady thickness and turns over indefinitely.
    Vessel {
        /// Radius of the vessel, in pixels.
        radius: u32,
    },
    /// A capillary lying in the plane, across the box from its left side to
    /// its right a quarter of the way down, held at full oxygen, that cells
    /// cannot enter.
    /// The box is a window onto a longer capillary: blood comes in through
    /// its left side and leaves through its right, which is what lets blood
    /// flow through the loops new vessels close with it. One cell is seeded
    /// against its lower wall, and the tissue grows into a layer along it,
    /// with three quarters of the box below to grow into.
    Capillary {
        /// Half its width, in pixels.
        radius: u32,
    },
}

impl OxygenSource {
    /// Whether oxygen comes from a vessel, of either kind, rather than a
    /// bath: then the medium is stroma that consumes, and the vessel is what
    /// is held.
    pub fn is_vessel(&self) -> bool {
        !matches!(self, Self::Bath)
    }
}

// ── Protein state ─────────────────────────────────────────────────────────────

/// Snapshot of all protein concentrations inside one cell.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProteinState {
    /// Ordered concentrations matching the network's protein list.
    pub values: Vec<Concentration>,
}

impl ProteinState {
    /// Create a state initialized to zero for `n` proteins.
    pub fn zeros(n: usize) -> Self {
        Self {
            values: vec![Concentration(0.0); n],
        }
    }
}

// ── Cell inputs from environment ──────────────────────────────────────────────

/// Extracellular signals sensed by a cell at its current position.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CellInputs {
    /// Local O2 concentration.
    pub o2: Concentration,
    /// Local EGF concentration.
    pub egf: Concentration,
    /// Local VEGF concentration (secreted by neighbors).
    pub vegf: Concentration,
    /// How squeezed the cell is by its neighbours, from zero (at or above
    /// its lineage's reference size) to one (no room at all).
    pub crowding: Concentration,
    /// Local level of the lethal stress, as a fraction of what the source
    /// holds while exposure is on. Zero when there is no exposure.
    pub stress: Concentration,
    /// Local level of the waste living cells release. Zero when the
    /// scenario has none.
    pub waste: Concentration,
    /// Local level of the factor dead cells release. Zero when the scenario
    /// has none.
    pub necrotic_factor: Concentration,
    /// Local level of the perturbation, as a fraction of what the source
    /// holds while it is on. Zero when the scenario has none.
    pub perturbation: Concentration,
}

// ── CPM parameters derived from ODE state ────────────────────────────────────

/// Mechanical parameters for one cell, derived from its protein state.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CellMechanics {
    /// Target volume in pixels.
    pub target_volume: Volume,
    /// Lambda volume (volume constraint strength).
    pub lambda_volume: f64,
}

// ── Simulation snapshot ───────────────────────────────────────────────────────

/// State of the whole simulation at one point in time, used for output.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SimSnapshot {
    /// Current Monte Carlo step.
    pub mcs: u64,
    /// Per-cell data.
    pub cells: Vec<CellSnapshot>,
}

/// State of one cell at one point in time.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CellSnapshot {
    /// Cell identifier.
    pub id: CellId,
    /// Biological type at this step.
    pub kind: CellKind,
    /// Pixel count.
    pub volume: Volume,
    /// Protein concentrations.
    pub proteins: ProteinState,
    /// Mean oxygen over the cell's pixels, as a fraction of the bath.
    pub oxygen: Concentration,
    /// The clone the cell belongs to.
    pub clone: CloneId,
}
