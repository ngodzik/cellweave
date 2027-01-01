# 29. A pressure that lets go

Pressed on one protein, is a tissue that can evolve held longer by a pressure kept up, or by one that lets go whenever the tissue falls?

## In the body

A cell that divides because a relay inside it is switched on depends on that relay. Chapter 28 followed it: a growth factor binds its receptor, the receptor switches on RAS, RAS switches on RAF, RAF **MEK** (the kinase that activates ERK), and MEK **ERK** (extracellular signal-regulated kinase), whose level tells the cell how large to grow. In the laboratory one protein of such a relay can be held down, by a molecule that blocks it or by silencing its gene, to see what the cell does without it. That is a **perturbation**: not damage to the cell, but pressure on one of its parts.

A cell deprived of ERK does two things. It stops growing. And it may die of it, because ERK does more than ask for size: it marks **BIM** (BCL2-interacting mediator of cell death) for destruction. BIM is one of the proteins that open the mitochondria and start the caspases, as BAX does (chapter 28). While ERK is high, BIM is destroyed as fast as it is made. When ERK falls, BIM stays, and the cell starts apoptosis (Ley and colleagues, 2003).

A population pressed this way is under **selection pressure**, the pressure of chapter 6 applied from outside: whatever lets a cell keep its ERK up, or do without it, now leaves more descendants. A cell that responds less to the perturbation is called **insensitive** here, by however much.

Ecology has an old observation about such pressures. Where two kinds compete for the same room, removing one hands the room to the other: **competitive release**. Applied to a tissue, it suggests a question. A pressure kept up kills the sensitive cells and leaves the room to whatever insensitive cells there are. A pressure that lets go whenever the tissue has fallen keeps sensitive cells alive, and they hold room the insensitive ones would otherwise take. Which holds a tissue longer?

## In cellweave

A **perturbation** in the configuration is a third field that comes in where oxygen does, after oxygen and the lethal stress (chapter 8), and it is solved as the stress is: held at its source while on, spreading by diffusion, taken up by every living pixel, zero everywhere while off.

```toml
[perturbation]
intensity = 1.0     # level held at the source while on
uptake = 0.00002    # what each living pixel takes up; here, as much as of oxygen
start = 400         # first step it can be on
pacing = { kind = "tracked", above = 40, below = 20 }   # or "continuous", or "periodic" with on and off
```

Each cell reads the mean over its pixels as a new network input, `perturbation`. What it does there is the network's to say, as for every input.

**The pacing** says when it is on (`Pacing`). `continuous` and `periodic` are the stress's two schedules. `tracked` is new: the perturbation is switched on when the living cells number `above` or more, off when they have fallen to `below` or fewer, and left as it was in between (`Perturbation::is_on`). It is the only thing in the model that reads the whole population to decide something, and it reads it at the start of the step, drawing nothing from the run's generator.

**The network** is `examples/networks/fuller-cell-perturbed.toml`, the fuller cell of chapter 28 with three changes. MEK gains a term that switches it off in proportion to the perturbation. A node BIM is added, held near 1 and destroyed on ERK's signal. And BAX is switched on by BIM as well as by p53.

```mermaid
flowchart LR
    V["vessel wall<br/>perturbation held while on"] -->|"diffuses, taken up<br/>on the way"| P["perturbation<br/>the cell reads"]
    P -->|"switches off"| M["MEK"]
    M --> E["ERK"]
    E -->|"size asked for"| G["growth"]
    E -->|"destroys"| B["BIM"]
    B --> X["BAX"]
    X -->|"sharp switch"| C["caspase"]
    C -->|"chance per step"| A["apoptosis"]
```

Settled with full oxygen, the network gives:

| perturbation the cell reads | MEK | ERK | BIM | size asked for, of the reference | chance of starting apoptosis, per step |
|---|---|---|---|---|---|
| 0 | 0.28 | 0.33 | 0.36 | 1.50 | 0.0001 |
| 0.1 | 0.21 | 0.22 | 0.45 | 1.33 | 0.0004 |
| 0.25 | 0.15 | 0.13 | 0.76 | 1.19 | 0.004 |
| 0.5 | 0.10 | 0.07 | 0.98 | 1.09 | 0.012 |
| 1 | 0.06 | 0.03 | 1.00 | 1.03 | 0.015 |

A cell divides at 1.4 times its reference size (chapter 4), so a tenth of the source's level is enough to stop it dividing, and a quarter kills it within a few hundred steps. Out of the perturbation's reach, MEK, ERK, RB and BCL2 are the fuller cell's to nine decimal places, which a test pins.

**Nothing says how to become insensitive.** A mutation scales one rate of one term (chapter 6), any of them: the hold the perturbation has on MEK, what MEK does to ERK, how fast ERK is lost, what ERK does to BIM, what BIM does to BAX. Some of those loosen the pressure and most do not.

**Measured out of the tissue.** `Simulation::insensitive_fraction` asks each living cell's network, on a copy, what its chance of starting apoptosis would be with full oxygen and the perturbation at half its intensity, and counts the cell as insensitive when that chance is under half the unmutated network's. A cell the perturbation does not reach is not counted for being out of reach, as for the stress (chapter 10).

### The experiment

`examples/cord-perturbed.toml` is the evolving cord of chapter 6, its cells carrying this network, daughters mutating one division in twenty, under a perturbation kept up from step 400. `examples/cord-perturbed-tracked.toml` differs by one line, its pacing: on at forty living cells or more, off at twenty or fewer. Under the same seed the two are the same history up to step 400, where the cord holds about fifty living cells.

```bash
./target/release/cellweave --config examples/cord-perturbed.toml --versus examples/cord-perturbed-tracked.toml --seeds 1-20
```

**The prediction, written before any run was read.** Under the tracked pacing the tissue escapes later than under the continuous one in most of the twenty seeds, and its share of insensitive cells at step 3000 is smaller: letting go leaves sensitive cells alive next to the vessel, where they hold the room the insensitive ones would take. It would fail if the tissue escaped as early or earlier in half the seeds or more, or ended with as large an insensitive share.

**It failed.** A tissue counts as escaped once its living cells outnumber one and a half times those it had when the perturbation started, and as brought down when it ends with a tenth of them or fewer.

| over twenty seeds | kept up | tracked |
|---|---|---|
| brought down by step 3000 | 17 | 0 |
| of those, no living cell left | 12 | 0 |
| escaped | 3 | 6 |
| living cells at the end, median (range) | 0 (0 to 135) | 30.5 (20 to 166) |
| steps the perturbation was on, median | 2600 | 2406 |

In three seeds (5, 17 and 20) the two arms are the same run to the last step: the tissue escapes before it has ever fallen to twenty cells, so the tracked perturbation never lets go, and it touches the edge of the box at steps 1276, 441 and 967. Whatever let those tissues escape was there before the pressure was, or arose within its first few hundred steps.

In the seventeen others the perturbation kept up brings the tissue down: no living cell is left in twelve, and one to three in five. The tracked one never does. It holds the tissue between its two bounds, and in three of those seeds (4, 14 and 15) the tissue then escapes, at steps 2020, 2960 and 1200, where the same history under a pressure kept up ends with one cell, none, and two. Of the seventeen tissues the tracked perturbation holds, eight end with more than nine cells in ten insensitive, one with a quarter, and eight with none.

Seed 1 shows how. Living cells at a few steps:

| step | kept up | tracked | tracked: on or off at that step |
|---|---|---|---|
| 400 | 51 | 51 | on |
| 500 | 39 | 39 | on |
| 600 | 26 | 26 | on |
| 800 | 11 | 37 | on |
| 1000 | 5 | 20 | off |
| 1200 | 1 | 33 | on |
| 1400 | 0 | 20 | on |
| 2000 | 0 | 21 | on |
| 2600 | 0 | 35 | on |
| 3000 | 0 | 22 | on |

The two are one run until step 668, where the tracked perturbation first lets go, at twenty cells. It comes back on at step 721, fifty-three steps later, the tissue having grown back to forty; it lets go five more times before step 3000, each time for 22 to 62 steps. In all it is on for 2313 of the 2600 steps, and the tissue ends at 22 cells, twenty of them insensitive.

### Why

The prediction took for granted that insensitive cells are there when the pressure starts, waiting for room. At fifty cells and one mutation in twenty divisions they mostly are not: in seventeen seeds of twenty nothing outgrows the pressure kept up, and where a few cells are left at step 3000, in five seeds, they are one to three. Kept up, it kills faster than mutation supplies anything it cannot kill, and the tissue is gone before variation arrives. Competitive release needs a competitor, and here there is none to release.

Letting go changes what the pressure does. Each time it is off, the cells left divide, and every division is a chance of a mutation; each time it comes back on, it removes the sensitive ones and keeps what responds less. The tracked perturbation is on for nine steps in ten and still never finishes, so it runs the selection of chapter 6 for 2600 steps on a tissue it keeps alive. The insensitive share it ends with is the result of that, not of anything the cells were given.

The second thing the prediction took for granted is a cost: that an insensitive cell grows less well than a sensitive one once the pressure is off. Nothing in the network makes it so. A cell whose RAF is switched on harder, the leading change in seed 1, asks for more size with or without the perturbation.

So the question of this chapter has, in this model, a plain answer: with no insensitive cell there at the start and no cost to becoming one, a pressure kept up does better on every count. The model does not say that holds elsewhere. It says which two things the opposite answer needs, and neither is here: a tissue large enough to hold insensitive cells before the pressure starts, and a price they pay when it is off.

### Watching it

In the viewer, colour by **perturbation** to see its field, hot at the vessel and falling away as oxygen does. The census says whether it is on, and the population plot shades every stretch it was, so the saw-tooth of the tracked pacing reads against the falls it causes.

```bash
cd viewer
cargo run --release -- --config ../examples/cord-perturbed-tracked.toml --view perturbation
```

## Choices, and why

**An input, not a rule about a node.** The engine knows nothing of MEK. The perturbation is one more name a term may read, and the file says which protein it presses on and how. Pressing on another protein is editing the file.

**Death through ERK, not beside it.** The perturbation could have been given a term of its own on caspase. It kills through BIM instead, because then a cell can only stop dying of it by getting its ERK back, or by changing what low ERK does: becoming insensitive and growing again are the same thing, as they are for a cell that depends on its relay.

**Tracked by the living cells, with two bounds.** One bound would switch at every step the count crosses it. Two make the pacing say what it means: bring the tissue down to half, then let it come back.

**Not offered to a gained link.** A mutation that rewires (chapter 11) may make a node read one of the first four inputs, those there were when rewiring was written. The perturbation is not among them (`REWIRED_INPUTS`), which keeps every run that rewires the run it was. The scenarios here do not rewire.

**Every earlier run is the run it was.** Without a `[perturbation]` there is no field, every cell reads zero, and nothing is drawn. The table of measurements gains a last column, `perturbation`, and a campaign's file three, `insensitive`, `perturbed` and `escaped_at`.

## What is a placeholder

- Every rate of the three changed nodes. They are set so that a cell out of reach is the fuller cell and one at the source has a chance near 0.015 a step of starting apoptosis, and are not measured.
- The uptake, oxygen's, so that the perturbation reaches wherever oxygen does. With a higher one the cells far from the vessel are a refuge, as in chapter 8, and the experiment is a different one.
- The bounds, forty and twenty, a little under what the cord holds and half that. With fifty cells one death is two percent of the tissue, and the pacing is coarse.
- The mutation rate, one division in twenty, the placeholder of chapter 6. It sets how soon variation arrives, which is what this result turns on.
- The size of the tissue. A cord holds some fifty living cells. A tissue of a million would hold insensitive cells before any pressure, and the answer could be the other one.
- The campaign was run once, with the values above. They were settled beforehand on three seeds: a hold on MEK half as strong, with an uptake two and a half times higher, left the tissue barely smaller, and a start at step 800 found most tissues already escaping the arrest of chapter 6. No other bounds were tried.

## Where the code is

- `crates/core/src/types.rs`: `Perturbation`, `Pacing` and `Perturbation::is_on`; the `perturbation` field of `CellInputs`.
- `crates/core/src/network.rs`: `perturbation` among `INPUT_NAMES`.
- `crates/engine/src/simulation.rs`: `Scenario::perturbation`; `settle_perturbation`, and `supply`, which it shares with the stress; `Simulation::perturbation`, `Simulation::perturbation_level` and `Simulation::perturbed_steps`; `StepReport::perturbation`.
- `crates/engine/src/evolution.rs`: `Simulation::insensitive_fraction` and `Simulation::responses_to_perturbation`.
- `crates/engine/src/measure.rs`: `Measurements::perturbation`.
- `crates/io/src/config.rs`: `[perturbation]`; the network among `SHIPPED_NETWORKS`.
- `src/campaign.rs`: `ESCAPE_FACTOR` and `BROUGHT_DOWN`, and the three columns.
- `crates/io/tests/perturbation.rs`: the pacing, the network against the fuller cell, the field, and the configurations refused.
- `viewer/src/paint.rs`: `View::Perturbation`.
- `examples/networks/fuller-cell-perturbed.toml`, `examples/cord-perturbed.toml`, `examples/cord-perturbed-tracked.toml`.

## References

- Ley R, Balmanno K, Hadfield K, Weston C, Cook SJ. [Activation of the ERK1/2 signaling pathway promotes phosphorylation and proteasome-dependent degradation of the BH3-only protein, Bim](https://doi.org/10.1074/jbc.M301010200). *J Biol Chem* 278, 18811-18816 (2003).
