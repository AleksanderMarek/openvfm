---
name: technical-docs
description: Write or rewrite documentation for human readers in this project, as a story in plain English. Use for any text in README files, docs/, studies/ or python/README.md, for Mermaid diagrams, for reports which a person will read, and for explaining a result or a decision to the user.
---

# Technical documentation

The reader must understand each sentence on the first reading. The usual fault of text by agents is **density**: every word is known, but the sentence is not understood. Write longer text if shorter text would be dense.

## Two places

- **For people**: README files, `docs/`, `studies/`, `python/README.md`. This skill applies.
- **For agents only**: `docs/agents/`. Notes there may be dense, and people do not read them. Begin each file with the line `> For agents. People: see <link to the page for people>.` Whatever a person needs for a decision must also be on a page for people, which never sends its reader to `docs/agents/` for an explanation.

## Reader

- A researcher who knows some FEM and some DIC, but not the VFM or this code. Today it is Aleksander, who uses the docs to steer the project and to notice when work leaves the direction they want.
- The VFM is a general method for any material model. Anisotropic plasticity is the case study of this project, because data exist for it. Introduce the method without it.

## Steps

1. **Choose the kind of page**, and keep to it. Done when one sentence says what the reader can do or understand after the page.

   | Kind | Content | Numbers |
   |---|---|---|
   | Overview (README, basic architecture) | what it is and why, for a new reader | almost none |
   | Technical page | how it works now | the few which support a decision |
   | Instructions | steps to do one task | settings only |
   | Record | evidence for one question, with command, data and date | as many as the argument needs |
   | Open problem | problem, present understanding, attempts, when we stop | one for each claim |

2. **Collect the facts** from code and records before writing. Done when each claim has a source.
3. **Write the story**: the problem, what we tried, what we found, what we decided. Describe the present state. Tell a repaired fault only if it teaches the reader something.
4. **Draw a diagram** if the page describes a process with branches or a loop, or how parts connect. Read [DIAGRAMS.md](DIAGRAMS.md) first.
5. **Check** with the list at the end. Done when every sentence passes.

## Explaining a result

**The reader has not seen the records.** You have just read them, so labels and steps which feel known to you are missing for the reader. Tell a study in this order, and leave no part out:

1. **The question**, in the words of the subject.
2. **What was done**: which material, simulated or real, which model was fitted to it, and on which data.
3. **What was compared**: the quantity with its name (r-values, flow curve, stress), and with what.
4. **What each outcome would mean**, before the numbers: "if Hill48 were correct, the three tests would give the same r-values".
5. **The values themselves**, a few of them, before any ratio or score made from them. Then say what the ends of the score mean: 1 is the whole effect, 0 is none.
6. **The conclusion** in one sentence, then what it does not show.

Three more rules:

- **Compare like with like.** Both sides differ only in what is studied. Name each difference which remains. If the only comparison is unfair, say so before its number.
- **Keep the labels of a record in the record**: "statement A", "size", "mixed", "fixed", "by the rule". A limit appears only with its meaning and who chose it. If it has no physical meaning, give the values and leave it out.
- **A simulation shows how large an effect can be.** Its material is an example and not the real one, so conclude about the size of the effect.

The same order holds for a question to the user: they can decide only if the question can be understood on its own. If they ask what a term means, the text has failed: correct the page too, not only the answer.

## Sentences

- **Ground each term before a sentence depends on it.** The reader knows it, or an earlier sentence explained it.
- **One idea in each sentence**, usually below 25 words, below 20 in instructions. Keep the "because", "so" and "but" which connect ideas when you split a sentence.
- **Name every step of a method**, in order, with what goes in and what comes out. "A Gaussian average gave a wrong H" hides that the average smooths displacements and that finite differences then give the strain. Check the steps in the code.
- **Complete sentences**, also in lists and tables of text. A list is for parallel items; an argument is written in paragraphs.
- **Name the subject.** Repeat the noun where "it", "this", "they" or "one" could mean two things.
- **Common words**, and one word for one meaning in the whole page. At most three nouns in a row: "the width of the fitting window".
- **"We"** did the work and "the author" decided it. Write "the author of this project" on pages about a paper, and "the user" only for somebody who uses the program. Active voice.
- **Explain a number in words**: what was measured, on what, and whether it is good. Give one pair of numbers in a sentence, never "1.62 / 0.74 to 0.20 / 0.22%".
- **State results as they are**, with misses and doubts. Simple words do not make a result more certain.

## Terms

| Write | Instead of |
|---|---|
| sensitivity-based virtual fields (SBVFs) at first use, then SBVFs | sensitivity fields, total fields |
| total SBVFs, incremental SBVFs, only where the two are compared. SBVFs alone means total, the default | total, incremental |
| frozen SBVFs, with their explanation at first use | fixed fields, fixed virtual fields |
| the uniform virtual field | uniform |
| linear strain fit, quadratic strain fit near edges; at first use, say that they fit a plane or a curved surface to the displacements | the plane, planes, quadratics |
| exact displacements from the FE model | exact |

`GLOSSARY.md` has the definitions and decides about terms. Add a missing term there, in words which a new reader understands. Further conventions: `docs/conventions.md`.

## Open problem pages

`docs/open-problems/` has one page for each problem which has taken more than one attempt. The page holds what we understand; GitHub issues hold the work. Rewrite the page after each attempt so that it stays about one screen long. Sections:

1. **Problem**: what is wrong, and how much it matters for the material parameters.
2. **What we understand**: the cause, and how certain it is.
3. **What we tried**: a sentence or two for each attempt, with a link to its record.
4. **When we stop**: the limit which the user set. Without a limit, write "Not set: the user decides".
5. **Issues**: a link to each issue, with what it adds and whether it is open. Each of these issues links back to the page.

**Before work on such a problem**, read its page. Start a new attempt only if it rests on an idea which is not on the page and the user has agreed to it.

## Example

Dense:

> Quadratics near edges cut the error on exact displacements from 1.62 / 0.74 to 0.20 / 0.22% on the demonstrator. They missed the rule set beforehand with noise at tight notches, for total fields, by 0.03 points.

Good:

> The linear strain fit fits a plane to the displacements around each point. Near a free edge, the plane cannot follow the change of the strain. We therefore tried a quadratic strain fit there, which uses a curved surface. Without noise this worked well: on the demonstrator, the error of the flow curve fell from 1.62% to 0.20% with the uniform virtual field.
>
> We then tested the quadratic strain fit on a second specimen, with tight notches and realistic noise. Before the test, we had decided that the quadratic fit must not be worse than the linear one. With SBVFs it was slightly worse: 1.81% against 1.78%. The linear strain fit therefore stayed the default.

## Check

Read the text once as the reader, from the top, and rewrite each sentence for which an answer is no:

1. Can it be understood without the record, the code or the sentence after it?
2. Is it clear what every pronoun and every number refers to?
3. Is every term known or explained above?
4. Does it say why the reader should care, or can it go?
5. Is every fact still the same as in its source?
6. Can a reader who knows only this page say what was done, what was compared with what, and what follows?
