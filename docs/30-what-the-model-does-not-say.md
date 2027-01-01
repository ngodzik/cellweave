# 30. What the model does not say

The placeholders, the missing units, and why emergence is the whole point.

## The one rule

Behaviour has to follow from the model, never from a rule that names the behaviour. A cell grows because its ERK is high, not because a flag says grow. A core dies because oxygen does not reach it, not because the code drew a circle. A cord keeps its thickness because births balance deaths, not because a counter holds it there.

This is not a stylistic preference. It is what makes a result mean something. If the necrotic core were placed by a rule, seeing one would say nothing about the hypothesis inside each cell. Because it is not, seeing one at a particular size, on two grids, near where a formula predicts it, says that the network, the diffusion, and the lattice agree with each other and with the closed form. That is a weak claim about cancer and a strong claim about the model, and the second is the one a simulator has to earn first.

The thresholds of chapter 4 are the closest thing to rules: 0.25 on survival, 0.45 on the hypoxia response, 1.4 on volume. They are the points where a continuous signal becomes a discrete fate, and no model avoids them. What they do not do is say where in space a fate lands. That is the test of whether a threshold is a rule in disguise: does it decide a location, or only a level?

## Few units

A pixel is roughly a micrometre, judged by a cell of radius 8 against a real tumour cell of 15 to 20 micrometres across, and chapter 25 puts it between 1 and about 1.3 from the size of melanoma spheroids' cells. A lattice step of the tumour is 0.3 to 0.9 hours, chapter 25 finds, from the model's spheroid doubling every 50 steps against melanoma cells doubling in 16 to 47 hours. Neither is fixed in the code. Until they are fixed, `D = 0.2` cannot be compared to the measured diffusion coefficient of oxygen in tissue, an uptake of `0.0003` cannot be compared to a measured consumption rate, and a cord fifty pixels deep cannot be compared to a cord 150 micrometres deep. Every number that depends on a unit is a placeholder.

**Calibration** is the work of fixing those units and then adjusting the constants until the model reproduces a measured result. For the sheet it has started: chapter 12 fixes a step at about 0.6 hours against the division rate of the mouse oesophagus, and checks two laws of clone sizes and the coordination of sisters; chapter 24 sets its clones against the mouse's, one by one, and finds them growing about six times as fast per division, and at best between a third and a half too large for a month. For the tumour it has begun: chapter 25 fixes the oxygen uptake on the radius at which melanoma spheroids form a core, finds the onset of arrest where they have it, the cycling rim twice too thick, and a cord with that uptake inside the range measured in a mouse tumour. The calibrated uptake is now every tumour's, and the program's default.

## The list

What is a placeholder today, gathered from the chapters:

| where | what | chosen so that |
|---|---|---|
| lattice | contact energies 16, 2, 11, 6; λ = 50; T = 10 | cells stay compact and fluctuate visibly |
| network | every rate constant | ERK saturates near 0.55; the network settles in 15 units; survival collapses near 5% oxygen |
| network | growth coefficient 1.5 | a stimulated cell can reach the division threshold at all |
| a fuller cell | every rate of its eighteen proteins; a Hill response of order two on MEK and on ERK; p27 half way at HIF-1α of 0.549; p21 just short of stopping the cycle alone at full stress | ERK, the arrest, the death by anoxia and the apoptosis under a stress fall where the simpler networks put them (chapter 28) |
| field | D = 0.2; uptake 0.00002 for every tumour | calibrated on measured melanoma spheroids (chapter 25): a disc forms its core where a sphere with their oxygen would; it was 0.0003, 0.00003 and 0.0001 by geometry before |
| field | stroma consumes at the tumour's rate | the medium beyond a cord does not fill up from the vessel |
| a volume | a voxel 2.975 µm; uptake 0.00017 with the medium stirred, divided by $1 + 2k$ with it still; a dead cell's debris losing 0.024 of its volume a step, paid at the edge of the dead tissue; four Monte Carlo sweeps a step; λ = 20; contact counted to the corners, each contact divided by 9, copies across faces; a cycle of 20 steps median, spread 0.3, a cell growing through it in a straight line | a ball forms its core where the measured spheroids do (chapter 27), fitted by Greenspan's relation; the loss Greenspan's model asks of the measured end against how fast the cells grow, $\gamma = 0.70$; sweeps enough for the tissue to carry what the core loses out to its surface; a surface that holds round; a tissue that does not divide all at once |
| a volume, opt-in | a waste every living pixel releases at 0.00025, arresting through p27 past a level of 1; a factor every dead pixel releases, killing through BCL2 past a level of 1, as fast as anoxia | the waste's level at the centre of a ball where oxygen arrests; the factor's threshold and rate those of anoxia, neither measured, and the factor not in the example since it runs away (chapter 27) |
| a volume, still medium | oxygen diffuses in the medium at 0.606, 3.03 times the tissue's, $k$ 0.33; the level next to the tissue that of a still medium around a ball | between 1.54 times, oxygen's two diffusions measured at 37 °C in tumour tissue and in culture medium, and about 6.7, a flowing medium's from measured surface levels; set against the measured end, where the cores' growth with size asks for 0.455; a well's depth left out (chapter 27) |
| fates | 0.25, 0.45, 1.4; division checked every 20 steps; resorption 2 pixels per step | the three fates are reachable, in the right order, at the right depths |
| clocks | 8 units of network time per lattice step | the network answers in 2 steps and a cell divides in 20 |
| evolution | mutation rate 1 in 20; factor between 1/2 and 2; every term equally likely | selection acts within a few thousand steps on changes large enough to alter a fate |
| lethal stress | intensity 1; uptake 0.0001; p53 and caspase rates; caspase half way at p53 of 0.4; fragmentation 8 pixels per step | continuous exposure empties the cord against its vessel and leaves a refuge, a periodic one lets it grow back |
| perturbation | intensity 1; uptake 0.00002, oxygen's; a hold on MEK at rate 2; BIM held near 1 at 0.1 and destroyed on ERK at 0.2, half way at ERK of 0.2; BAX switched on by BIM at 0.046; tracked between 40 and 20 living cells, from step 400 | a cell out of reach is the fuller cell, with a chance of starting apoptosis near one in ten thousand a step; one at the source stops growing and has a chance near 0.015; the bounds a little under what the cord holds and half that (chapter 29) |
| epithelium | NOTCH's baseline 0.001 and crowding at 0.3, half way at 75% of reference size; shedding 6 pixels per step; cells 10 pixels across; mutation rate 1 in 100 | NOTCH set on the mouse oesophagus's clones (chapter 24), the setting nearest them of those tried, still a third too large at a month and five times at six months; the rest so that the layer turns over in a few hundred steps and holds its size on a 200 pixel grid |
| competition | a ceiling on the size a cell asks for at 1.5 times its reference, what a normal cell asks for; three mutations in ten rewiring | a growth signal buys no size, and a NOTCH term can be lost outright |
| units | 0.56 hours per step for the sheet; 0.3 to 0.9 for the tumour | a living cell of the sheet divides about every 104 steps, a mouse oesophageal basal cell every 2.4 days; the tumour's spheroid doubles every 50 steps, melanoma cells in 16 to 47 hours |
| tracing | every cell marked at step 1000; a committed cell still in the layer counted as a basal cell | marked past the tiled sheet's first waves of division |
| lesion | NOTCH's baseline at 0.7 or 0.3 of its rate; 15 pixels around the centre; at step 4000 | fitter than a normal cell, less fit than a NOTCH-loss clone, about seven cells, in a sheet already covered by mutant clones |
| a silent patch | every living cell within 30 pixels of a point to the right of the vessel, at step 120; read at step 300 | a patch placed before the first sprout, large enough to matter: with the marked network it holds more than half the tumour at step 300 |
| vessels | a wall sprouts at VEGF 0.5; VEGF's reach 30 pixels; tips a pixel per step, 16 pixels apart; new vessel 5 pixels across, perfused at once or once joined, regressing after 100 steps without blood when told to; cells in the way crushed, or pushed along straight lines when told to | a cord whose cells starve calls vessels to them within a few hundred steps, in a 300 pixel box |
| a capillary | seven pixels wide, a quarter of the way down a 300 pixel box; uptake 0.0001; a wall sprouts at VEGF 0.3 | a layer as deep as the cord's sleeve, and walls that sprout at all |
| flow | Poiseuille's law in two dimensions, conductance as the fourth power of the radius over the length; pressure 1 at the inlet, 0 at the outlet; a vessel carries blood above a millionth of the capillary's own flow | blood goes where a difference of pressure sends it, and nowhere else |
| delivery | half of full delivery at a tenth of the capillary's own flow | vessels carrying little blood deliver little, and the capillary all |
| pruning | a sprout carrying under a fiftieth of the capillary's own flow for 100 steps regresses | the weakest loops go, the strong ones stay |
| immunity | from step 200; one arrival in ten steps; a kill one step in twenty of contact, five at most; 300 steps of life; chemokine reach 20 pixels | immune cells that reach the tumour and kill a few cells a day, without clearing a cord at once; the killing is now the measured rate, a chance of 0.3 a step and 20 kills at most (chapter 25); it was 0.05 and 5 |
| escape | PD-L1 settling near 0.17, made from the growth factor, shielding in proportion to its level, costing nothing | a shield mutation can move by about a tenth either way |

## What is not there

- **Only oxygen, crowding and VEGF are coupled.** Growth factor is the same hardcoded input for every cell. VEGF is secreted into a field only where vessels can grow (chapter 14), and what it calls for is a vessel: no cell reads it.
- **Mostly two dimensions.** A tumour in a bath or around a vessel can grow in a volume (chapter 26), but sheets, capillaries lying in the plane, vessels that grow, flow, immune cells and lesions still run only in the plane. A voxel is coarser than a pixel, some 2.5 to 3 µm, and the contact energies and temperature were set for four neighbours, not six.
- **Tumour and normal tissue meet only in the sheet.** A lesion can be placed in the sheet (chapter 13), as a patch of the basal layer with a network of its own. The tumours of chapters 5 to 10, grown from one cell around a vessel or in a bath, still live in boxes of their own, with no normal tissue around them.
- **Only the field is parallel.** The Monte Carlo step, which moves the pixels, runs on one core. It draws its proposals from one random sequence, and splitting it would change which run a seed names.
- **No picture on disk.** Snapshots record every cell's state and the oxygen it reads, not the grid. The viewer draws the grid live, but saves nothing; the two pictures in chapter 5 came from a debugging dump that is not in the code.

## What a result from this model is

A hypothesis worth testing. Never a result about cancer. The model can say that a given network, under given assumptions about oxygen and mechanics, produces a given tissue, and it can say it reproducibly, on any machine, byte for byte. It cannot say that the network is what is inside a real cell, or that the assumptions hold in a real tumour. Those are for experiments, and the value of the model is in saying which experiment is worth running.

What it can do that an experiment cannot is the counterfactual: the same population, the same seed, one constant changed, so the difference between two runs is attributable to that constant and to nothing else. That is the reason for the determinism check on every push, and it is why every placeholder above is a named constant with a comment rather than a number in the middle of an expression.
