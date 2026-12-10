import source from "../../../docs/specs/language.md?raw"

/** The language reference, without the title and status that head the specification. */
export const reference = source.slice(source.indexOf("## Programs"))

export function slug(heading: string): string {
  return heading.toLowerCase().replace(/\W+/g, "-")
}

/** The reference's own headings, for the navigation. */
export const headings = [...reference.matchAll(/^## (.+)$/gm)].map(
  (match) => match[1]
)
