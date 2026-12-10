import { SearchIcon } from "lucide-react"
import { Dialog } from "radix-ui"
import { useEffect, useState } from "react"
import repository from "virtual:repository"

import { sentence } from "@/lib/claims"
import { headingText, slug } from "@/lib/markdown"
import { addressOf, SECTIONS } from "@/lib/site"
import { cn } from "@/lib/utils"

type Entry = { title: string; place: string; href: string; weight: number }

const MOST = 30

async function build(): Promise<Entry[]> {
  const { default: index } = await import("virtual:claims")
  const pages = SECTIONS.flatMap((section) =>
    section.items.map(({ title, href }) => ({
      title,
      place: section.title,
      href,
      weight: 4,
    }))
  )
  const known = new Set(pages.map((page) => page.href))
  const documents = repository.documents.flatMap(({ file, title }) => [
    ...(known.has(addressOf(file))
      ? []
      : [{ title, place: "Document", href: addressOf(file), weight: 3 }]),
    ...index.headings[file].map((heading) => ({
      title: headingText(heading),
      place: title,
      href: `${addressOf(file)}#${slug(headingText(heading))}`,
      weight: 1,
    })),
  ])
  const programs = [...repository.library, ...repository.examples].flatMap(
    ({ file, name }) => {
      const title = name.replaceAll("_", " ")
      const href = addressOf(file)
      // Only library and experiment pages list their claims one by one.
      const anchored = !href.includes("?")
      return [
        {
          title,
          place: file.startsWith("src/lib") ? "Library" : "Program",
          href,
          weight: 3,
        },
        ...index.programs[file].claims.map((claim) => ({
          title: claim.kind === "theorem" ? sentence(claim.name) : claim.name,
          place: `${claim.kind === "theorem" ? "Theorem" : claim.kind === "law" ? "Law" : "Reduction"} in ${title}`,
          href: anchored ? `${href}#${claim.name}` : href,
          weight: claim.kind === "theorem" ? 1 : 2,
        })),
      ]
    }
  )
  return [...pages, ...documents, ...programs]
}

/** Entries that hold every word, with the closest titles first. */
function find(entries: Entry[], query: string): Entry[] {
  const words = query.toLowerCase().replaceAll("_", " ").split(/\s+/)
  const asked = words.filter(Boolean)
  if (!asked.length) return entries.filter((entry) => entry.weight === 4)
  const scored = entries.flatMap((entry) => {
    const title = entry.title.toLowerCase().replaceAll("_", " ")
    const text = `${title} ${entry.place.toLowerCase()}`
    if (!asked.every((word) => text.includes(word))) return []
    const start = title.startsWith(asked.join(" ")) ? 6 : 0
    const inTitle = asked.every((word) => title.includes(word)) ? 4 : 0
    return [
      {
        entry,
        score: entry.weight + start + inTitle - title.length / 100,
      },
    ]
  })
  return scored
    .sort((a, b) => b.score - a.score)
    .slice(0, MOST)
    .map(({ entry }) => entry)
}

export function Search() {
  const [open, setOpen] = useState(false)
  const [entries, setEntries] = useState<Entry[]>([])
  const [query, setQuery] = useState("")
  const [at, setAt] = useState(0)
  const found = find(entries, query)

  useEffect(() => {
    function onKey(event: KeyboardEvent) {
      if (
        (event.key === "k" && (event.metaKey || event.ctrlKey)) ||
        (event.key === "/" &&
          !(event.target as HTMLElement).closest(
            "input, textarea, [contenteditable]"
          ))
      ) {
        event.preventDefault()
        setOpen(true)
      }
    }
    addEventListener("keydown", onKey)
    return () => removeEventListener("keydown", onKey)
  }, [])

  useEffect(() => {
    if (open && !entries.length) build().then(setEntries, () => setOpen(false))
  }, [open, entries])

  function move(step: number) {
    const next = Math.max(0, Math.min(found.length - 1, at + step))
    setAt(next)
    document.getElementById(`found-${next}`)?.scrollIntoView({
      block: "nearest",
    })
  }

  return (
    <Dialog.Root open={open} onOpenChange={setOpen}>
      <Dialog.Trigger className="flex h-9 items-center gap-2 rounded-lg border px-3 text-sm text-muted-foreground hover:text-foreground focus-visible:outline-2 focus-visible:outline-ring">
        <SearchIcon className="size-4" />
        <span className="max-sm:sr-only">Search</span>
        <kbd className="hidden font-sans text-xs lg:inline">Ctrl K</kbd>
      </Dialog.Trigger>
      <Dialog.Portal>
        <Dialog.Overlay className="fixed inset-0 z-40 bg-[#1e1027]/50" />
        <Dialog.Content
          aria-describedby={undefined}
          className="fixed top-[10vh] left-1/2 z-50 flex max-h-[75vh] w-[min(40rem,calc(100vw-2rem))] -translate-x-1/2 flex-col overflow-hidden rounded-lg border bg-background"
        >
          <Dialog.Title className="sr-only">Search</Dialog.Title>
          <input
            autoFocus
            value={query}
            onChange={(event) => {
              setQuery(event.target.value)
              setAt(0)
            }}
            onKeyDown={(event) => {
              if (event.key === "ArrowDown") move(1)
              else if (event.key === "ArrowUp") move(-1)
              else if (event.key === "Enter")
                document.getElementById(`found-${at}`)?.click()
              else return
              event.preventDefault()
            }}
            role="combobox"
            aria-expanded
            aria-controls="found"
            aria-activedescendant={found.length ? `found-${at}` : undefined}
            aria-label="Search"
            placeholder="Laws, theorems, experiments, and pages"
            className="border-b bg-transparent px-4 py-3.5 text-lg outline-none placeholder:text-muted-foreground"
          />
          <div id="found" role="listbox" className="overflow-auto p-2">
            {found.map(({ title, place, href }, i) => (
              <a
                key={`${href} ${title}`}
                id={`found-${i}`}
                role="option"
                aria-selected={i === at}
                tabIndex={-1}
                href={href}
                onClick={() => setOpen(false)}
                onPointerMove={() => setAt(i)}
                className={cn(
                  "block rounded-md px-3 py-2",
                  i === at && "bg-muted"
                )}
              >
                <span className="block leading-snug">{title}</span>
                <span className="text-sm text-muted-foreground">{place}</span>
              </a>
            ))}
            {entries.length > 0 && !found.length && (
              <p className="p-3 text-muted-foreground">
                Nothing has all of these words. Try fewer of them.
              </p>
            )}
          </div>
        </Dialog.Content>
      </Dialog.Portal>
    </Dialog.Root>
  )
}
