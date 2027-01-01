# Glossary

Every word the course uses, in one place. Chapter numbers point to where each is explained.

**Adhesion** (1). Cells sticking to each other through surface proteins. Modelled as a lower contact energy between cells of the same kind.

**Anastomosis** (14). Two vessels joining. Here a sprout's tip that comes within a pixel of another vessel joins it and stops.

**Angiogenesis** (14). New blood vessels growing from existing ones, towards tissue that calls for them with VEGF.

**Anoxia** (2). Oxygen so low the cell cannot make energy. Below 15% of the source's level in cellweave, damage to survival begins.

**Apoptosis** (2, 4, 8). Programmed, orderly cell death that a cell starts itself: it packs itself into fragments its neighbours clear. Here a chance per step set by the network's apoptosis node.

**Arm** (10). One configuration in a comparison, run under the same seeds as the other.

**Ball, sphere formula** (26). The oxygen at the centre of a ball of radius R taking up u in a bath falls short by u R² / 6D, where a disc's falls short by u R² / 4D: a ball forms its core at about 1.22 times a disc's radius.

**Basal layer** (7). The bottom layer of an epithelium, the only one that divides. Cells leave it upwards when they differentiate.

**Bath** (3). A large stirred volume of liquid around a tissue whose oxygen never drops. Modelled by holding every medium pixel the bath can reach at 1.0.

**BAX** (28). BCL2-associated X protein. Made when p53 rises, it opens the mitochondria and starts the caspases; BCL2 binds it and holds it back. In the fuller cell, what caspase answers.

**BCL2** (2). B-cell lymphoma 2, a survival protein. When it falls below 0.25 the cell is necrotic.

**BIM** (29). BCL2-interacting mediator of cell death. A protein that opens the mitochondria as BAX does, destroyed on ERK's signal: a cell whose ERK falls keeps its BIM and starts apoptosis.

**Capillary** (3, 18). The finest blood vessel, where oxygen leaves the blood. No cell in the body is further than 100 to 200 micrometres from one. Here also a vessel lying across the box, which blood enters on one side and leaves on the other.

**Caspase** (8). The enzymes that carry out apoptosis, cutting the cell's own proteins apart. Here one node, switched on sharply by p53, or in the fuller cell of chapter 28 by BAX.

**CDK, cyclin-dependent kinase** (28). A kinase that works only bound to a cyclin. CDKs phosphorylate RB and so let a cell leave G1.

**Cell cycle** (27). What a cell goes through from its birth to its division: a first gap (G1), copying its DNA (S), a second gap (G2) and mitosis (M). With `[cycle]`, each cell draws at its birth how many steps its cycle lasts, log-normal around a median, and does not divide before they have passed.

**Cell competition** (7, 11). Cells eliminating their neighbours by outdoing them. In chapter 7 cells with higher ERK press their neighbours small, and the squeezed ones differentiate and leave; chapter 11 shows the oesophagus's pattern needs cells that do not compete by size.

**Cellular Potts model, CPM** (1). Cells as sets of pixels on a lattice, moving pixel by pixel to lower an energy.

**Chemokine** (22). A small protein cells secrete to attract other cells, which climb its gradient. Here what living tumour cells secrete, and immune cells climb.

**Chemotaxis** (22). A cell moving up the gradient of something it senses. Here an immune cell extending a pixel up the chemokine's gradient saves energy in proportion to the difference.

**Clonal sweep** (6). One clone outcompeting the rest and taking over the population.

**Clone** (6). Every cell descended from one mutated ancestor with no further mutation in between. The first cell founds clone 0.

**Co-option** (16, 18). A tumour growing along the vessels already there instead of calling new ones. In some tumours the co-opted vessels then regress.

**Common random numbers** (10). Comparing two configurations under the same seeds, pair by pair, so the history they share drops out and what differs is what differs between them.

**Competitive release** (29). Where two kinds compete for the same room, removing one hands the room to the other. Why a pressure that kills the sensitive cells could favour the insensitive ones, if there are any.

**Contact energy, J** (1). What a piece of boundary between two cells of given kinds costs.

**Contact inhibition** (7). A cell with no room around it behaving differently from one with room: here, differentiating more readily.

**Contact order** (27). How far two pixels count as touching, for the contact energy: across a face only at 1, as everywhere before chapter 27; at 3 in a volume across edges and corners too, the 26 voxels around a voxel, so that a boundary costs nearly the same whatever its direction, and a tissue rounds into a ball rather than a cube. Copies are proposed across faces whatever it is.

**Convergent evolution** (6). The same outcome reached through different changes. Seven evolving cords out of eight outgrew their steady state, by at least three routes.

**Cord, tumour cord** (5). Tumour tissue living around a vessel out to the depth oxygen reaches, dead beyond. A steady state with turnover.

**Counterfactual** (9). The history that would have been: the same run with one event changed and everything else identical. The difference from the real run is that event's effect.

**Coverage** (11). The share of the living cells whose lineage carries a change to a node, whatever the change does: what sequencing reports gene by gene.

**Crowding** (7). How squeezed a cell is: how far below its reference size it sits, as a fraction of it. An input every network can read, like oxygen.

**Cyclin** (28). A protein whose level rises and falls through the cell cycle and switches on a CDK. Cyclin D is made on ERK's signal, cyclin E on E2F's.

**Debris loss** (27). The share of a dead cell's volume its debris loses each step, broken down into fluid that leaves the tissue; the tissue closes over what goes, and gives it up at its surface. What stops a spheroid growing, in Greenspan's model and here.

**Depth** (26). The number of slices of the lattice. One is a plane, run exactly as it always was; more is a volume.

**Determinism** (1, 9, 14, 16, 28). The same seed gives the same simulation, byte for byte. Checked on every push.

**Differentiation** (7). A cell giving up dividing to become a specialised cell. In an epithelium, a basal cell that commits leaves the layer. Here, a chance per step set by the network's differentiation node.

**Diffusion, D** (3). Oxygen wandering from where there is more to where there is less. D is how fast.

**Division** (4). A cell past 1.4 times its lineage's reference volume is cut along a line through its centre of mass; the daughter inherits a copy of the network, or with the mutation rate a copy with one rate changed.

**Drift** (6). A variant spreading or vanishing by chance rather than because of what it does.

**Driver** (9). A mutation that gave the cells carrying it an advantage the tumour grew from. Here, one whose suppression changes the history.

**E2F** (28). The transcription factor that reads the genes a cell needs to copy its DNA, held by RB until RB is phosphorylated.

**Early tumour, lesion** (13, 15). A microscopic patch of abnormal cells that has only just formed. Here a patch placed at one step, carrying a network of its own: in the sheet, where whether it survives depends on its fitness relative to the clones around it, within a window (13); or in a tumour, as a subclone placed by hand (16).

**EGF** (2). Epidermal growth factor, the growth signal. A hardcoded input for every cell today.

**EGFR** (28). The EGF receptor: it crosses the membrane, binds EGF outside, and switches RAS on inside.

**Emergence** (6, 7, 12, 14, 20, 28). Behaviour that follows from the model without any rule naming it. The necrotic core, the compact cell, the cord's thickness.

**Endothelial cell** (14). A cell of the thin layer that lines every blood vessel. The cells that sprout.

**Energy, Hamiltonian, H** (1). The number every configuration of the lattice has, which the Monte Carlo lowers.

**Epithelium** (7). Tissue made of sheets of cells, lining the skin, the gut, the oesophagus. Where most cancers start.

**Equivalent radius** (5). The radius of a disc with the same area as a shape. How every radius in a tissue's measurements is taken.

**ERK** (2). Extracellular signal-regulated kinase, the last relay of the growth pathway. Sets the target volume.

**Exposure** (8). When and how strongly the lethal stress is held at its source: an intensity, a start, and a schedule, continuous or periodic.

**Extracellular matrix** (17). The mesh of protein fibres between cells. A sprout makes its way through it, its tip cell digesting it in front.

**Field** (3). One value per pixel, here the oxygen concentration.

**Free rider** (15). A cell that benefits from what its neighbours secrete without secreting any itself.

**FUCCI** (25, 27). The fluorescent ubiquitination cell cycle indicator: two fluorescent proteins, one marking a cell in the first gap of its cycle and one marking it past copying its DNA, so that a section through a tissue shows where cells cycle and where they have stopped.

**Gone** (4, 7). A cell that has left the tissue for good: resorbed to nothing after dying, or shed after differentiating. Its slot is empty; the lattice keeps a tombstone.

**Growth factor** (2). A molecule other cells release meaning "grow". EGF here.

**HIF-1α** (2). Hypoxia-inducible factor 1 alpha, the protein that accumulates as oxygen falls. Above 0.45 the cell is quiescent.

**Hitchhiking** (6). A neutral mutation spreading because it shares a lineage with one that pays off.

**Hypoxia** (2, 3). Too little oxygen, but enough to live on. Distinct from anoxia.

**Immunoediting** (22, 23). The immune system shaping a tumour: eliminating it, holding it in equilibrium, or selecting the cells that escape it.

**Insensitive** (29). Said of a cell whose network, under a perturbation, gives under half the chance of starting apoptosis the unmutated network would. Asked of the network out of the tissue, so that being out of reach does not count.

**Jacobi** (3). The plain way to relax a field, one full update from the previous state. Replaced by SOR for steady states.

**Killer T cell, cytotoxic T lymphocyte** (22). An immune cell that recognises an infected or abnormal cell and kills it by contact. Here an immune cell of the lattice that arrives through a vessel carrying blood.

**Kinase** (2). An enzyme that activates another protein by attaching a phosphate group.

**Kolmogorov-Smirnov distance** (24). The largest gap, over every size, between the shares of two samples at or below that size: 0 for samples from one distribution, 1 for two that do not overlap.

**Lattice** (1). A regular grid, the word from garden trellis. Here 200 by 200 pixels.

**Lethal stress** (8). An abstract agent that comes in where oxygen does, is taken up by the cells it reaches, and raises what the network says it raises. Stands for nothing in particular.

**Lineage reference volume** (4). The size a lineage divides at, inherited unchanged. How a cell type keeps its size across generations.

**Lineage tracing** (7, 12, 24). Marking cells with a heritable label and following what their descendants become. A sheet labels every cell as its own clone, and `[tracing]` marks every cell again once the sheet has settled.

**Loss of function** (11). A mutation that stops a gene's product from working, rather than turning it up or down. Here a lost term, through rewiring.

**MAPK cascade** (28). RAF, MEK and ERK, three kinases each switching on the next: the mitogen-activated protein kinase cascade.

**MDM2** (28). Mouse double minute 2, the protein that marks p53 for destruction. p53 has the cell make it, so a rise of p53 brings on what lowers it.

**Medium** (1, 3). Empty pixels, identity 0. Liquid in a bath; stroma around a vessel.

**MEK** (28). MAPK/ERK kinase: switched on by RAF, it switches ERK on by attaching two phosphates.

**Monte Carlo step, MCS** (1). One attempt per pixel to change hands, 40,000 on the default grid. The lattice's unit of time.

**Muller plot** (6). Every clone's share of the population over time, stacked, so a sweep is a band that widens.

**Mutation** (6). A heritable change. Here one rate of a daughter's network scaled by a factor between one half and two.

**Mutation rate** (6). The probability that a daughter is born with a mutation. One in twenty in the evolving cord, a placeholder.

**Necrosis, necrotic** (2, 4, 27). Death by energy failure. A kind on the lattice: stops consuming, network frozen, resorbed, or with a debris loss broken down where it lies.

**Necrotic factor** (27). What dying cells release that stops and kills the living around them (Freyer, 1988), diffusing out through the spheroid; released here by every dead pixel and read by each cell's network. Not tumour necrosis factor (TNF), a cytokine of immune cells.

**Necrotic core** (5). The dead centre of a spheroid too large for oxygen to reach.

**Neutral drift** (7, 12). Clones winning and losing by chance alone, when no cell is better than another. The number of clones falls and the survivors grow.

**NOTCH, NOTCH1** (7, 11). A receptor that pushes a basal cell to differentiate. Its loss lets a clone keep more cells in the basal layer; mutated in 12 to 80% of the cells of a middle-aged or elderly oesophagus. Here NOTCH clones cover the layer only when cells do not press and a mutation can lose NOTCH's baseline.

**Obstacle** (1, 3). A pixel no cell can take. A vessel is an obstacle held at full oxygen.

**ODE** (2). Ordinary differential equation: rates of change in time only. The network is five of them.

**p21** (28). p21Cip1, or WAF1: a cyclin-dependent kinase inhibitor made when p53 rises, the way p53 pauses a cell. In the fuller cell, a second brake on cyclin E beside p27.

**p27** (27). p27Kip1, a cyclin-dependent kinase inhibitor: a protein that holds a cell in the first gap of its cycle (G1). Higher in the arrested inner cells of melanoma spheroids. Here the node that arrests a cell in `ras-erk-waste.toml`, raised by HIF-1α and by the waste; in the fuller cell of chapter 28, the brake HIF-1α puts on cyclin E.

**p53** (8). The protein that rises when a cell is damaged and decides between repair and apoptosis. Here switched on by the stress; in the fuller cell of chapter 28 it also raises MDM2, p21 and BAX.

**Pacing** (29). When a perturbation is on: continuous, periodic, or tracked, switched on at one count of living cells and off at a lower one.

**Passenger** (9). A mutation carried along by a lineage that won for other reasons. Here, one whose suppression leaves the history identical to the last bit.

**PD-L1** (23). Programmed death-ligand 1, a protein on a cell's surface that holds back the killer T cells that touch it. Here the node a tumour network may name as its evasion, which shields a cell in proportion to its level.

**PDE** (3). Partial differential equation: rates of change in time and space. Oxygen is one.

**Perfusion** (14, 16, 19). Blood flowing through a vessel. Here a sprout carries blood, and oxygen, from its first pixel, or only once its tip has joined another vessel and closed a loop.

**Perturbation** (29). Pressure on one protein of the cells' networks, from an abstract agent that comes in where oxygen does. What it presses on is the network file's to say; in the shipped example, MEK.

**Phosphorylation** (28). Attaching a phosphate group to a protein, which is how a kinase switches its target on or off.

**Pixel** (1). One square of the lattice, about a micrometre, carrying one identity and one oxygen value.

**Poiseuille's law** (19). The flow through a tube is the difference of pressure across it times the fourth power of its radius, over its length and the blood's viscosity. A vessel twice as wide carries sixteen times as much.

**Progenitor share** (24). The share of basal cells still dividing rather than committed to leave: 0.65 in the mouse oesophagus as Piedrafita and colleagues fit it.

**Proliferating** (4). Alive, cycling, dividing. The default fate under enough oxygen.

**Pruning** (16, 21). A vessel network removing some of its segments, usually those carrying the least blood, after growing more than it keeps.

**Public good** (15). Something everyone nearby can use and nobody can keep to themselves, such as a factor a cell secretes into the space around it.

**Quiescent** (4). Alive, not dividing. Hypoxia response above 0.45.

**RAF** (28). Rapidly accelerated fibrosarcoma, the kinase RAS switches on, and which switches MEK on.

**RAS** (2). The switch at the start of the growth pathway. Stuck on in one cancer in three.

**RB** (28). The retinoblastoma protein, which holds E2F and so the cell in G1 until cyclin-dependent kinases phosphorylate it. In the fuller cell, the node whose height stops the cycle.

**Red-black** (3). An order for an SOR sweep: the grid coloured like a chessboard, every red pixel updated from its black neighbours, then every black one from the new reds. Each colour can be updated in parallel.

**Refuge** (8, 10). Where a stress does not reach: here the hypoxic, quiescent edge of the cord, the cells it is used up before reaching.

**Regression** (16). A vessel segment disappearing: its channel collapses and its cells move into the vessels that stay. Here a sprout that still carries no blood a set number of steps after it started is taken back, with every sprout grown from it.

**Relaxation** (3). Iterating a field until it stops moving: its steady state.

**Resistance** (10). A cell whose network, asked out of the tissue, responds to the stress at under half the unmutated network's chance of apoptosis.

**Resorption** (4). Dead tissue being cleared. Two pixels per step here.

**Restriction point** (28). The point in G1 past which a cell divides whatever its growth signal does next, set by the loop between RB, E2F and cyclin E.

**Reversion** (13). Undoing a clone's mutation at one step, in every cell carrying it, as switching a gene back does in an experiment. The run is the real one until that step.

**Rewiring** (6). A mutation that changes which terms a network has rather than how strong one is: a node loses a term, or gains a link to an input or another node.

**RK4** (2). Fourth order Runge-Kutta, the scheme that advances the network's equations.

**Seed** (1). The number that starts the random draws. Same seed, same run.

**Selection** (6). Variants leaving more descendants because of what they do where they are. Nobody chooses the winner.

**Selection pressure** (6, 29). Whatever in a cell's surroundings makes some variants leave more descendants than others: the shortage of oxygen, the shortage of room, or a pressure applied from outside.

**Single progenitor model** (12, 24). Every dividing basal cell alike; a division makes two dividing cells, two differentiating ones, or one of each, by chance and on average one of each. In the mouse oesophagus each of the first two happens one division in ten.

**Sister fates, r** (12, 24). What the two cells of one division do next. r is the chance both divide, which equals the chance both leave; a quarter if sisters were independent, below a quarter when they tend to do opposite things, as in the mouse and in the sheet. In the sheet it does not set how fast clones grow: a daughter that leaves long after its birth leaves its clone to drift meanwhile.

**Snapshot** (4, 28). A file listing every living cell's state and the oxygen it reads, one per interval.

**SOR** (3). Successive over-relaxation, the sweep that solves for a steady state in about L passes rather than L².

**Spheroid** (5). A ball of tumour cells grown in liquid. Starves from the inside past a few hundred micrometres.

**Sprout** (14). A new vessel growing out of the wall of an existing one, led by a tip cell.

**Stalk cell** (14). An endothelial cell behind the tip of a sprout, which divides and makes the new vessel's tube. Not modelled as a cell here: the tip lays vessel behind it.

**Steady state, equilibrium** (3). A field that has stopped changing. Where oxygen always is, at the scale of a cell's decisions.

**Still medium** (27). Medium nothing stirs, so that oxygen reaches a tissue's surface only by diffusing through it, and the medium next to the surface is depleted the more, the more the tissue takes up. Here a bath whose level next to a spheroid in a volume is that of a still medium around a ball, in the spheroid in a volume and wherever a configuration asks for it.

**Stroma** (3). Ordinary tissue between and around tumour cells. Consumes too.

**Target volume** (1, 4, 11). The size a cell tries to be, set by its ERK, up to a ceiling when the network sets `max_target`.

**Temperature, T** (1). How often a costly move is accepted anyway. The noise knob.

**Tip cell** (14). The endothelial cell leading a sprout. It climbs the VEGF gradient and does not divide. Here a point that moves up the gradient.

**Turnover** (5). Births balancing deaths in a population of steady size.

**Uptake, u** (3). What a pixel of tissue takes up per unit time. A sink in the field's equation.

**VEGF** (2, 14). Vascular endothelial growth factor, the call for new vessels. Secreted into a field that diffuses and decays where vessels can grow; computed and unheard elsewhere.

**Vessel** (3, 5, 14). Obstacle pixels held at full oxygen: a disc in the middle of the box, and whatever has grown from it.

**Viable depth** (5). How far living tissue reaches from where its oxygen comes in: from the edge inward in a spheroid, from the wall outward around a vessel.

**Volume constraint, λ** (1). The cost of being a different size than the target, times a stiffness lambda.

**Voter model** (24). Every cell that leaves replaced by the daughter of a neighbour, picked at random. The most local replacement a sheet could have, with nothing coordinating sisters.


**Voxel** (26). A pixel of a lattice in a volume: a little cube with six neighbours, four in its slice and one in each slice beside it.

**Waste** (27). Greenspan's inhibitor: something every living cell releases, which diffuses and which the bath washes away, so that it is highest in a spheroid's middle and holds cells there out of their cycle. Here an optional field a cell's network reads as its `waste` input.
