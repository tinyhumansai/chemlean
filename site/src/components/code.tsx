import type { ReactNode } from "react"

const PYTHON =
  /(?<comment>#.*|"""[\s\S]*?""")|(?<string>"[^"\n]*")|(?<word>@(?:theorem|law|main)\b|\b(?:from|import|def|return|not|and|or)\b)/g

const COLORS = {
  comment: "text-muted-foreground",
  string: "text-violet",
  word: "font-semibold",
}

/** Enough highlighting to read a program by. */
function highlight(source: string): ReactNode[] {
  const parts: ReactNode[] = []
  let end = 0
  for (const match of source.matchAll(PYTHON)) {
    const { comment, string } = match.groups!
    const kind = comment ? "comment" : string ? "string" : "word"
    parts.push(
      source.slice(end, match.index),
      <span key={match.index} className={COLORS[kind]}>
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
      className="overflow-x-auto rounded-lg border bg-card p-4 font-mono text-sm leading-relaxed focus-visible:outline-2 focus-visible:outline-ring"
    >
      <code>{python ? highlight(source) : source}</code>
    </pre>
  )
}
