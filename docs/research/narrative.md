# Why chemistry needs a programming language

This page sets out the argument that the rest of this review tests. It comes from Lee Cronin, a
chemist at the University of Glasgow, talking to Lex Fridman in March 2022. The
[clip](https://www.youtube.com/watch?v=eHn15-5omjY) is part of
[episode 269](https://lexfridman.com/lee-cronin/).

YouTube did not let us download its captions, so the quotations below come from two published
transcripts ([one](https://podcastshelf.com/en/podcasts/lex-fridman/lee-cronin/transcript),
[two](https://exa.ai/library/podcast/dklpnxbf21w/episode/pym1dv3997r)). Both were made by
machine and disagree in small ways. One writes "chempilation" where the other writes
"chemulation".

These are claims made in conversation. The [synthesis](synthesis/README.md) review checks them
against the published work.

## The argument

**Results in chemistry do not run.** Cronin calls the electronic laboratory notebook "a data
cemetery", because nobody will reproduce what is in it. He describes a molecule that could
matter to patients taking three years to make again. A program could be downloaded and executed.

**So find the abstraction.** He asked for the chemical version of a Turing machine: an imaginary
robot that can make any molecule. His answer has four steps, repeated as often as needed:

1. reaction: put reagents together
2. workup: stop the reaction
3. separation: take the mixture apart
4. purification: keep the part you want

**Then write a language over it.** The language is XDL, also written χDL. It began as an XML
format and gained loops and conditions. It has a small set of operations, such as add, heat, and
stir. Chemical engineers told him that he had only rediscovered their unit operations. He agreed,
and said that being trivial is why it is good.

**Then compile it to the hardware that is there.** The equipment is described as a graph. A
procedure runs on any equipment whose graph can carry out its steps and has the resources. When it
can, it compiles, or "chempiles".

**Chemists should not have to become programmers.** They type what they would normally do. The
software turns that into XDL, and a linter checks it.

Asked why chemistry needs a universal language, he had listed these reasons: reliability,
interoperability, collaboration, less ambiguity, lower cost, more safety, discovery, molecular
customization, and publishing chemistry as executable code.

## Two halves of one language

XDL says how to make a substance. Chemlean says what must be true of it. Neither does the other's
job.

| Question | XDL | Chemlean today |
| --- | --- | --- |
| What is the substance? | a named reagent | its atoms, in order, and its charge |
| What happens? | a list of operations | a balanced reaction |
| What makes a program wrong? | the equipment cannot carry it out | a law, a unit, or a theorem fails |
| What does it compile to? | operations on a graph of equipment | nothing; it runs as Python |
| What is the result? | a substance in a flask | a checked claim |

The XDL column describes the interview only. The review has the details and the exceptions.

This suggests what Chemlean could add: a place where a claim about matter and the procedure that
tests it sit in one file, and where the checker finds the mistakes before anything is mixed.

## What "compile" means here

The word has three meanings in this review, and they need different work:

1. **Checking.** Turn a program into a list of problems. Chemlean does this now.
2. **Fast execution.** Turn a program into machine code, so that checks and simulations finish
   sooner. Chemlean does not do this.
3. **Chempilation.** Turn a procedure into steps for particular equipment. Chemlean does not do
   this.

## Where Chemlean falls short of the argument

- **No structures.** A species is a list of atoms. It has no bonds or shape, so it cannot say
  which molecule a procedure makes when several share a formula.
- **No procedures.** There are no vessels, steps,