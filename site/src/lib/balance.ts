/** The reaction in the demo, and the same balance check that the language makes. */

export type Element = "C" | "H" | "O"

/** In the order the checker lists them for this reaction. */
export const ELEMENTS: Element[] = ["C", "H", "O"]

type Term = {
  name: string
  formula: string
  atoms: Partial<Record<Element, number>>
}

export const REACTANTS: Term[] = [
  { name: "methane", formula: "CH4", atoms: { C: 1, H: 4 } },
  { name: "oxygen", formula: "O2", atoms: { O: 2 } },
]

export const PRODUCTS: Term[] = [
  { name: "carbon_dioxide", formula: "CO2", atoms: { C: 1, O: 2 } },
  { name: "water", formula: "H2O", atoms: { H: 2, O: 1 } },
]

export const UNBALANCED = [1, 1, 1, 1]
export const BALANCED = [1, 2, 1, 2]

/** Write one side of a reaction, leaving out coefficients of 1 as the checker does. */
function format(
  terms: Term[],
  coefficients: number[],
  key: "name" | "formula",
  times: string
): string {
  return terms
    .map((term, i) =>
      coefficients[i] === 1
        ? term[key]
        : `${coefficients[i]}${times}${term[key]}`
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
  const reaction = `${format(REACTANTS, left, "formula", " ")} -> ${format(PRODUCTS, right, "formula", " ")}`
  const code = `${format(REACTANTS, left, "name", " * ")} >> ${format(PRODUCTS, right, "name", " * ")}`
  return { code, reaction, tally, problems, balanced: problems.length === 0 }
}
