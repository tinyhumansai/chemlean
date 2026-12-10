import type { ReactNode } from "react"

const PYTHON =
  /(?<comment>#.*)|(?<string>"""[\s\S]*?"""|f?"[^"\n]*")|(?<mark>^@\w+)|(?<word>\b(?:from|import|def|return|not|and|or|for|in|if|else|while|is|lambda|with|class|raise|assert|True|False|None)\b)|(?<number>\b\d[\d_]*\b)/gm

/** Enough highlighting to read a program by. */
export function highlight(source: string): ReactNode[] {
  const parts: ReactNode[] = []
  let end = 0
  for (const match of source.matchAll(PYTHON)) {
    const kind = Object.entries(match.groups!).find(([, text]) => text)![0]
    parts.push(
      source.slice(end, match.index),
      <span key={match.index} className={`tok-${kind}`}>
        {match[0]}
      </span>
    )
    end = match.index + match[0].length
  }
  return [...parts, source.slice(end)]
}

export function Code({
  children,
  python = false,
}: {
  children: string
  python?: boolean
}) {
  const source = children.trimEnd()
  return (
    // Focusable, so that a wide program can be scrolled from the keyboard.
    <pre
      tabIndex={0}
      className="program rounded-lg border bg-card focus-visible:outline-2 focus-visible:outline-ring"
    >
      <code>{python ? highlight(source) : source}</code>
    </pre>
  )
}
