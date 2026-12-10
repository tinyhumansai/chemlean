/** The reaction in the demo, and the same balance check that the language makes. */

type Element = "C" | "H" | "O"

/** In the order the checker lists them for this reaction. */
export const ELEMENTS: Element[] = ["C", "H", "O"]

type Term = { formula: string; atoms: Partial<Record<Element, number>> }

export const REACTANTS: Term[] = [
  { formula: "CH4", atoms: { C: 1, H: 4 } },
  { formula: "O2", atoms: { O: 2 } },
]

export const PRODUCTS: Term[] = [
  { formula: "CO2", atoms: { C: 1, O: 2 } },
  { formula: "H2O", atoms: { H: 2, O: 1 } },
]

export const UNBALANCED = [1, 1, 1, 1]
export const BALANCED = [1, 2, 1, 2]

/** Write one side of a reaction, leaving out coefficients of 1 as the checker does. */
function format(terms: Term[], coefficients: number[]): string {
  return terms
    .map(({ formula }, i) =>
      coefficients[i] === 1 ? formula : `${coefficients[i]} ${formula}`
    )
    .join(" + ")
}

function count(terms: Term[], coefficients: number[], element: Element) {
  return terms.reduce(
    (total, { atoms }, i) => total + (atoms[element] ?? 0) * coefficients[i],
    0
  )
}

export function inspect(coefficients: number[]) {
  const left = coefficients.slice(0, REACTANTS.length)
  const right = coefficients.slice(REACTANTS.length)
  const tally = ELEMENTS.map((element) => ({
    element,
    left: count(REACTANTS, left, element),
    right: count(PRODUCTS, right, element),
  }))
  const problems = tally
    .filter((row) => row.left !== row.right)
    .map(
      (row) =>
        `  ${row.element}: ${row.left} on the left, ${row.right} on the right`
    )
  const reaction = `${format(REACTANTS, left)} -> ${format(PRODUCTS, right)}`
  return { reaction, tally, problems, balanced: problems.length === 0 }
}
