# Catalogue: programs that search

Part of [the competitor analysis](README.md). This page lists programs that look for something: laws,
programs, reactions, molecules, or materials. [The other page](catalogue-calculators.md) lists those
that calculate. Together they name 348 programs. A few dozen of them are compared in depth on the
other pages of this folder; the rest are only listed here.

Read on 2026-12-10. Stars, dates, and most licences come from GitHub itself. Where GitHub could not
name a licence, we read the file. "None found" means that we found no licence, so do not copy from it.
A dash means that the program is not on GitHub; its licence is then as commonly stated, and we did not
check it. The descriptions are ours. Stars show how well known a program is, and not how good it is.

## Laws from data

They look for a short formula that fits. Read closely in [discovering laws](discovering-laws.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [PySR](https://github.com/astroautomata/PySR) | evolves formulas and keeps the best for each length | Python | Apache-2.0 | 4,333 | 2026-11 |
| [SymbolicRegression.jl](https://github.com/astroautomata/SymbolicRegression.jl) | the engine under PySR | Julia | Apache-2.0 | 823 | 2026-11 |
| [AI-Feynman](https://github.com/SJ001/AI-Feynman) | splits a formula by units and symmetry, then tries every short one | Python | MIT | 791 | 2021-05 |
| [gplearn](https://github.com/trevorstephens/gplearn) | evolves formulas, in the style of scikit-learn | Python | BSD-3-Clause | 1,901 | 2026-01 |
| [operon](https://github.com/heal-research/operon) | evolves formulas fast, with trees in flat memory | C++ | MIT | 230 | 2026-11 |
| [deep-symbolic-optimization](https://github.com/dso-org/deep-symbolic-optimization) | a neural network learns to write formulas | Python | BSD-3-Clause | 742 | 2026-01 |
| [LLM-SR](https://github.com/deep-symbolic-mathematics/LLM-SR) | a language model proposes forms, and numbers are fitted | Python | MIT | 291 | 2025-07 |
| [pykan](https://github.com/KindXiaoming/pykan) | neural networks whose parts can be read off as formulas | Python | MIT | 16,337 | 2025-01 |
| [pysindy](https://github.com/dynamicslab/pysindy) | finds the few terms of an equation of motion | Python | MIT | 1,936 | 2026-03 |
| [DataDrivenDiffEq.jl](https://github.com/SciML/DataDrivenDiffEq.jl) | the same idea in Julia, with several methods | Julia | MIT | 434 | 2026-11 |
| [SISSO](https://github.com/rouyang2017/SISSO) | builds millions of features from measured properties and keeps one or two | Fortran | Apache-2.0 | 384 | 2026-01 |
| [PyDimension](https://github.com/xiaoyuxie-vico/PyDimension) | learns numbers without units from data | Python | MIT | 52 | 2026-04 |
| [AI-Newton](https://github.com/Science-Discovery/AI-Newton) | builds concepts from simulated experiments, then laws | Python | MIT | 108 | 2026-01 |
| [srbench](https://github.com/cavalab/srbench) | compares programs that look for formulas | Python | GPL-3.0 | 334 | 2026-10 |
| [llm-srbench](https://github.com/deep-symbolic-mathematics/llm-srbench) | the same for language models | Python | none found | 134 | 2025-07 |
| [NewtonBench](https://github.com/HKUST-KnowComp/NewtonBench) | tests whether agents find laws that were altered | Python | MIT | 166 | 2026-02 |
| [AI Poincaré](https://arxiv.org/abs/2011.04698) | counts and finds conserved quantities from paths | Python | none given | - | - |

## Programs, proofs, and conjectures

They look for a program, a proof, or a statement. Read closely in [discovering laws](discovering-laws.md) and [creativity](creativity.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [funsearch](https://github.com/google-deepmind/funsearch) | a language model rewrites one function, and a scorer keeps the best | Python | Apache-2.0 | 1,164 | 2024-02 |
| [alphaevolve_results](https://github.com/google-deepmind/alphaevolve_results) | results of AlphaEvolve, whose program is closed | Python | Apache-2.0 | 312 | 2026-01 |
| [openevolve](https://github.com/algorithmicsuperintelligence/openevolve) | an open version of AlphaEvolve | Python | Apache-2.0 | 7,995 | 2026-12 |
| [ShinkaEvolve](https://github.com/SakanaAI/ShinkaEvolve) | another, which needs fewer tries | Python | Apache-2.0 | 1,601 | 2026-12 |
| [alphatensor](https://github.com/google-deepmind/alphatensor) | ways to multiply matrices, found by playing a game | Python | Apache-2.0 | 2,873 | 2022-10 |
| [alphadev](https://github.com/google-deepmind/alphadev) | short sorting programs, found the same way | Python | Apache-2.0 | 740 | 2023-06 |
| [alphageometry](https://github.com/google-deepmind/alphageometry) | proves olympiad geometry | Python | Apache-2.0 | 4,913 | 2026-01 |
| [alphaproof-nexus-results](https://github.com/google-deepmind/alphaproof-nexus-results) | proofs in Lean written by a closed program | Lean | Apache-2.0 | 338 | 2026-06 |
| [formal-conjectures](https://github.com/google-deepmind/formal-conjectures) | open problems stated in Lean | Lean | Apache-2.0 | 1,510 | 2026-12 |
| [LeanDojo-v2](https://github.com/lean-dojo/LeanDojo-v2) | trains and tests provers on Lean | Python | MIT | 170 | 2026-11 |
| [RamanujanMachine](https://github.com/RamanujanMachine/RamanujanMachine) | guesses continued fractions for constants, by matching digits | Python | none found | 357 | 2021-11 |
| [TxGraffiti2](https://github.com/RandyRDavila/TxGraffiti2) | states inequalities about tables of examples, in the tradition of Graffiti | Python | MIT | 10 | 2026-01 |
| [quickspec](https://github.com/nick8325/quickspec) | finds the equations that a set of functions obeys, by testing | Haskell | BSD | 272 | 2026-08 |
| [IsaHipster](https://github.com/moajohansson/IsaHipster) | finds lemmas and proves them in Isabelle | Isabelle | none found | 20 | 2019-09 |
| [Fermat](https://github.com/trishullab/Fermat) | lets a model invent what makes a concept interesting | Python | Apache-2.0 | 10 | 2026-04 |
| [am](https://github.com/white-flame/am) | Lenat's AM of 1977, which invented concepts in arithmetic | Lisp | none found | 96 | 2024-01 |
| [EURISKO](https://github.com/seveno4/EURISKO) | its successor, which also changed its own rules | Lisp | none found | 70 | 2024-04 |
| [AutoGraphiX](https://gerad.ca/fr/papers/1957/view) | conjectures about graphs, by searching for extreme ones | - | closed | - | - |

## Artificial scientists

Language models that choose a question, run code, and write it up. Read closely in [discovering laws](discovering-laws.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [AI-Scientist](https://github.com/SakanaAI/AI-Scientist) | writes whole papers on machine learning | Python | own terms | 15,109 | 2026-12 |
| [AI-Scientist-v2](https://github.com/SakanaAI/AI-Scientist-v2) | the same, with a tree of experiments | Python | own terms | 7,615 | 2026-12 |
| [robin](https://github.com/Future-House/robin) | proposes drugs and plans the tests, with people in the laboratory | Python | Apache-2.0 | 771 | 2026-04 |
| [paper-qa](https://github.com/Future-House/paper-qa) | answers questions from papers, with citations | Python | Apache-2.0 | 9,762 | 2026-10 |
| [AgentLaboratory](https://github.com/SamuelSchmidgall/AgentLaboratory) | takes an idea from a person and does the rest | Python | MIT | 5,963 | 2025-08 |
| [AI-Researcher](https://github.com/HKUDS/AI-Researcher) | from papers to new methods and code | Python | none found | 5,940 | 2026-11 |
| [codescientist](https://github.com/allenai/codescientist) | combines ideas from papers and tests them in code | Python | Apache-2.0 | 354 | 2026-03 |
| [Curie](https://github.com/Just-Curieous/Curie) | runs experiments under strict rules | Python | Apache-2.0 | 374 | 2025-09 |
| [Denario](https://github.com/Denario-AI/Denario) | writes papers from a description of data | Python | GPL-3.0 | 626 | 2026-10 |
| [Biomni](https://github.com/snap-stanford/Biomni) | an agent with many tools for biology | Python | Apache-2.0 | 4,144 | 2026-11 |
| [chemcrow-public](https://github.com/ur-whitelab/chemcrow-public) | a language model with tools for chemistry | Python | MIT | 972 | 2024-12 |
| [coscientist](https://github.com/gomesgroup/coscientist) | a language model that drives laboratory robots | Python | Commons Clause | 215 | 2025-08 |
| [Google AI co-scientist](https://www.nature.com/articles/s41586-026-10644-y) | a tournament of hypotheses | - | closed | - | - |
| [Kosmos](https://arxiv.org/html/2511.02824) | long runs over data and papers | - | closed | - | - |

## Choosing and running experiments

Read closely in [discovering laws](discovering-laws.md) and [discovering chemistry](discovering-chemistry.md). For laboratory languages, see [synthesis](../synthesis/README.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [PyTheus](https://github.com/artificial-scientist-lab/PyTheus) | designs quantum optics experiments as graphs | Python | MIT | 212 | 2025-10 |
| [GWDetectorZoo](https://github.com/artificial-scientist-lab/GWDetectorZoo) | detectors of gravitational waves designed by Urania | Python | none found | 27 | 2024-01 |
| [botorch](https://github.com/meta-pytorch/botorch) | picks the next experiment from a model with doubt | Python | MIT | 3,670 | 2026-12 |
| [Ax](https://github.com/meta/Ax) | the same, ready to use | Python | MIT | 2,859 | 2026-12 |
| [baybe](https://github.com/emdgroup/baybe) | the same, for chemists | Python | Apache-2.0 | 540 | 2026-12 |
| [summit](https://github.com/sustainable-processes/summit) | optimizes the conditions of reactions | Python | MIT | 156 | 2024-07 |
| [olympus](https://github.com/the-matter-lab/olympus) | compares ways to plan experiments | Python | MIT | 110 | 2023-08 |
| [ChemOS](https://github.com/the-matter-lab/ChemOS) | runs a laboratory that plans for itself | Python | Apache-2.0 | 66 | 2020-03 |
| [alabos](https://github.com/CederGroupHub/alabos) | runs the robots of A-Lab | Python | MIT | 57 | 2026-08 |
| [bluesky](https://github.com/bluesky/bluesky) | runs experiments at synchrotrons | Python | BSD-3-Clause | 245 | 2026-12 |
| [pylabrobot](https://github.com/PyLabRobot/pylabrobot) | one language for many liquid-handling robots | Python | MIT | 680 | 2026-12 |
| [opentrons](https://github.com/Opentrons/opentrons) | protocols for one family of robots | Python | Apache-2.0 | 542 | 2026-12 |
| [ChemputerSoftware](https://github.com/croningp/ChemputerSoftware) | runs the Chemputer | Python | BSD-3-Clause | 110 | 2022-07 |

## Searching for what is different

They keep what is unlike anything seen. Read closely in [creativity](creativity.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [pyribs](https://github.com/icaros-usc/pyribs) | keeps the best of every kind instead of the best of all | Python | MIT | 273 | 2026-11 |
| [QDax](https://github.com/adaptive-intelligent-robotics/QDax) | the same, on graphics cards | Python | MIT | 369 | 2025-10 |
| [poet](https://github.com/uber-research/poet) | invents problems together with their solutions | Python | Apache-2.0 | 270 | 2020-04 |
| [dropfactory_exploration](https://github.com/croningp/dropfactory_exploration) | a curious robot that explores oil droplets | Python | none found | 1 | 2020-03 |
| [holmes](https://github.com/flowersteam/holmes) | explores patterns, and learns what "different" means on the way | Python | MIT | 6 | 2020-11 |
| [Lenia](https://github.com/Chakazul/Lenia) | smooth cellular automata with lifelike shapes | Python | MIT | 3,914 | 2022-03 |
| [asal](https://github.com/SakanaAI/asal) | looks for artificial life with models that see | Python | Apache-2.0 | 494 | 2025-10 |
| [assembly_go](https://github.com/croningp/assembly_go) | counts the fewest steps to build a molecule | Go | AGPL-3.0 | 7 | 2024-04 |
| [RAF](https://github.com/wimhor/RAF) | finds sets of reactions that make their own catalysts | C++ | GPL-3.0 | 1 | 2026-11 |

## Finding reactions and mechanisms

Read closely in [discovering chemistry](discovering-chemistry.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [RMG-Py](https://github.com/ReactionMechanismGenerator/RMG-Py) | grows a mechanism by adding what forms fastest | Python | MIT | 551 | 2026-11 |
| [ARC](https://github.com/ReactionMechanismGenerator/ARC) | works out rates for it | Python | MIT | 55 | 2026-12 |
| [chemoton](https://github.com/qcscine/chemoton) | explores reactions by quantum chemistry | Python | BSD-3-Clause | 71 | 2025-10 |
| [yarp](https://github.com/Savoie-Research-Group/yarp) | breaks and forms a few bonds in every way | Python | BSD-4-Clause | 44 | 2026-11 |
| [AutoMeKin-X](https://github.com/ComputationalChem-USC/AutoMeKin-X) | finds reactions from molecules that are shaken | Shell, Python | MIT | 9 | 2026-12 |
| [KinBot](https://github.com/zadorlab/KinBot) | finds reactions of one gas molecule | Python | BSD-3-Clause | 68 | 2026-12 |
| [sella](https://github.com/zadorlab/sella) | finds the top of a barrier | Python | LGPL | 192 | 2026-09 |
| [pyGSM](https://github.com/ZimmermanGroup/pyGSM) | grows a path from start to end | Python | MIT | 85 | 2026-08 |
| [pysisyphus](https://github.com/eljost/pysisyphus) | paths, barriers, and optimization | Python | GPL-3.0 | 135 | 2025-10 |
| [autodE](https://github.com/duartegroup/autodE) | energy along a reaction, from two lines of text | Python | MIT | 220 | 2026-11 |
| [crest](https://github.com/crest-lab/crest) | the shapes that a molecule can take | Fortran | LGPL-3.0 | 376 | 2026-06 |
| [mod](https://github.com/jakobandersen/mod) | rewrites molecules as graphs, by stated rules | C++ | GPL-3.0 | 43 | 2026-10 |
| [rexgen_direct](https://github.com/connorcoley/rexgen_direct) | predicts products with a network | Python | GPL-3.0 | 161 | 2019-10 |
| [rxnmapper](https://github.com/rxn4chemistry/rxnmapper) | learns which atom goes where | Python | MIT | 389 | 2026-11 |
| [rxn_yields](https://github.com/rxn4chemistry/rxn_yields) | predicts yields | Python | MIT | 142 | 2022-01 |
| [GoodVibes](https://github.com/patonlab/GoodVibes) | corrects the free energies that other programs give | Python | MIT | 186 | 2026-10 |
| [aqme](https://github.com/patonlab/aqme) | automates steps around quantum chemistry | Python | MIT | 8 | 2024-06 |
| [GRRM and AFIR](https://afir.sci.hokudai.ac.jp) | pushes molecules together to make them react | - | closed | - | - |
| [Allchemy](https://allchemy.net) | thousands of expert rules, run forwards | - | closed | - | - |

## Planning how to make a molecule

Read closely in [discovering chemistry](discovering-chemistry.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [aizynthfinder](https://github.com/MolecularAI/aizynthfinder) | searches backwards to what can be bought | Python | MIT | 930 | 2026-04 |
| [retro_star](https://github.com/binghong-ml/retro_star) | the same, with a learned guide | Python | MIT | 177 | 2022-07 |
| [syntheseus](https://github.com/microsoft/syntheseus) | compares such planners fairly | Python | MIT | 222 | 2026-11 |
| [ASKCOS-legacy-v0](https://github.com/ASKCOS/ASKCOS-legacy-v0) | planning, conditions, and products; now on GitLab | Python | MPL-2.0 | 279 | 2023-11 |
| [mhn-react](https://github.com/ml-jku/mhn-react) | picks reaction rules with a network | Python | own terms | 50 | 2023-09 |
| [rdchiral](https://github.com/connorcoley/rdchiral) | applies rules without losing handedness | Python | MIT | 194 | 2023-09 |
| [ord-schema](https://github.com/open-reaction-database/ord-schema) | a shared format for reactions that were run | Python | Apache-2.0 | 117 | 2026-12 |
| [Synthia (Chematica)](https://doi.org/10.1038/s41586-020-2855-y) | expert rules; its routes were run in the laboratory | - | closed | - | - |

## Listing and inventing molecules

Read closely in [discovering chemistry](discovering-chemistry.md). For notation, see [molecules](../molecules/README.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [surge](https://github.com/StructureGenerator/surge) | lists every molecule of a formula | C | Apache-2.0 | 102 | 2026-03 |
| [MAYGEN](https://github.com/MehmetAzizYirik/MAYGEN) | the same, in Java | Java | MIT | 59 | 2026-11 |
| [REINVENT4](https://github.com/MolecularAI/REINVENT4) | a network that writes molecules towards a goal | Python | Apache-2.0 | 925 | 2026-12 |
| [Reinvent](https://github.com/MolecularAI/Reinvent) | its predecessor | Python | Apache-2.0 | 381 | 2023-10 |
| [molecule-generation](https://github.com/microsoft/molecule-generation) | builds molecules from common parts | Python | MIT | 326 | 2024-01 |
| [icml18-jtnn](https://github.com/wengong-jin/icml18-jtnn) | builds them as trees of parts | Python | MIT | 565 | 2021-04 |
| [GB_GA](https://github.com/jensengroup/GB_GA) | evolves molecules as graphs | Python | MIT | 97 | 2021-06 |
| [ChemTS](https://github.com/tsudalab/ChemTS) | tree search over SMILES | Python | none found | 172 | 2019-01 |
| [moses](https://github.com/molecularsets/moses) | compares such programs | Python | MIT | 1,002 | 2023-06 |
| [guacamol](https://github.com/BenevolentAI/guacamol) | compares them on goals | Python | MIT | 539 | 2022-07 |
| [selfies](https://github.com/the-matter-lab/selfies) | a notation in which every text is a molecule | Python | Apache-2.0 | 865 | 2025-05 |
| [GDB](https://gdb.unibe.ch) | lists of all small molecules that obey simple rules | - | free data | - | - |
| [MOLGEN](https://www.molgen.de) | lists every molecule of a formula | - | closed | - | - |

## Finding materials

Read closely in [discovering chemistry](discovering-chemistry.md).

| Program | What it is for | Written in | Licence | Stars | Last change |
| --- | --- | --- | --- | --- | --- |
| [materials_discovery](https://github.com/google-deepmind/materials_discovery) | data of GNoME: 381,000 predicted crystals | Python | Apache-2.0 | 1,255 | 2026-04 |
| [mattergen](https://github.com/microsoft/mattergen) | draws crystals with wanted properties | Python | MIT | 1,875 | 2026-12 |
| [cdvae](https://github.com/txie-93/cdvae) | an early network that draws crystals | Python | MIT | 383 | 2022-04 |
| [PyXtal](https://github.com/MaterSim/PyXtal) | random crystals that have a chosen symmetry | Python | MIT | 397 | 2026-12 |
| [pymatgen](https://github.com/materialsproject/pymatgen) | analyzes materials, and tells which are stable | Python | MIT | 2,031 | 2026-12 |
| [matminer](https://github.com/hackingmaterials/matminer) | turns materials into numbers to learn from | Python | BSD-style | 634 | 2026-11 |
| [qmpy](https://github.com/wolverton-research-group/qmpy) | runs the database OQMD | Python | MIT | 147 | 2022-08 |
| [jarvis](https://github.com/usnistgov/jarvis) | data and tools from NIST | Python | NIST terms | 415 | 2025-08 |
| [mattersim](https://github.com/microsoft/mattersim) | learned forces for nearly every element | Python | MIT | 617 | 2026-12 |
| [fairchem](https://github.com/facebookresearch/fairchem) | learned forces, trained on large sets | Python | MIT | 2,386 | 2026-12 |
| [mace](https://github.com/ACEsuit/mace) | learned forces that respect symmetry | Python | MIT | 1,456 | 2026-12 |
| [nequip](https://github.com/mir-group/nequip) | an earlier one of that kind | Python | MIT | 977 | 2026-11 |
| [flare](https://github.com/mir-group/flare) | learns forces while it simulates, and knows its doubt | Python | MIT | 366 | 2026-09 |
| [orb-models](https://github.com/orbital-materials/orb-models) | fast learned forces | Python | Apache-2.0 | 633 | 2026-11 |
| [chgnet](https://github.com/CederGroupHub/chgnet) | learned forces that know about charge | Python | BSD-style | 414 | 2026-11 |
| [matgl](https://github.com/materialyzeai/matgl) | learned models of materials as graphs | Python | BSD-3-Clause | 580 | 2026-12 |
| [deepmd-kit](https://github.com/deepmodeling/deepmd-kit) | learned forces for very large simulations | Python | LGPL-3.0 | 2,104 | 2026-12 |
| [schnetpack](https://github.com/atomistic-machine-learning/schnetpack) | networks for molecules and solids | Python | MIT | 946 | 2026-11 |
| [torchani](https://github.com/aiqm/torchani) | learned forces for organic molecules | Python | MIT | 568 | 2026-12 |
| [spglib](https://github.com/spglib/spglib) | finds the symmetry of a crystal | C | BSD-3-Clause | 379 | 2026-12 |
| [aiida-core](https://github.com/aiidateam/aiida-core) | runs calculations and records where each number came from | Python | MIT | 621 | 2026-12 |
| [atomate2](https://github.com/materialsproject/atomate2) | ready-made chains of calculations | Python | BSD-style | 365 | 2026-12 |
| [pyiron](https://github.com/pyiron/pyiron) | a workbench for such chains | Python | BSD-3-Clause | 471 | 2025-10 |
| [elate](https://github.com/coudertlab/elate) | shows how a crystal gives way to force | Python | MIT | 93 | 2025-09 |
| [AFLOW](https://aflow.org) | a database and its tools | C++ | GPL-3.0 | - | - |
| [NOMAD](https://nomad-lab.eu) | shares calculations of materials | Python | Apache-2.0 | - | - |
