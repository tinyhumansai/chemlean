import { useLayoutEffect, useRef, useState } from "react"

import { to } from "@/lib/site"
import { cn } from "@/lib/utils"
import { above, beneath, layers, theories } from "@/lib/world"

const EDGES = [...theories.values()].flatMap((theory) =>
  theory.deeper.map((deeper) => [theory.name, deeper] as const)
)

const words = (name: string) => name.replaceAll("_", " ")

/** A line from a theory to the deeper one it rests on, once the names have been laid out. */
function curve(from: DOMRect, to: DOMRect, origin: DOMRect): string {
  const down = to.top > from.top
  const level = Math.abs(to.top - from.top) < 4
  const x1 = from.left + from.width / 2 - origin.left
  const x2 = to.left + to.width / 2 - origin.left
  const y1 = (down || level ? from.bottom : from.top) - origin.top
  const y2 = (down && !level ? to.top : to.bottom) - origin.top
  const bend = level ? 22 : (y2 - y1) / 2
  return `M${x1} ${y1} C${x1} ${y1 + bend} ${x2} ${level ? y2 + bend : y2 - bend} ${x2} ${y2}`
}

function Names({ of, choose }: { of: string[]; choose(name: string): void }) {
  return (
    <span className="flex flex-wrap gap-x-3">
      {of.map((name) => (
        <button key={name} className="link" onClick={() => choose(name)}>
          {words(name)}
        </button>
      ))}
    </span>
  )
}

/** Every theory in the library. Choosing one shows what it rests on, down to the bottom. */
export function WorldMap({ initial }: { initial: string }) {
  const [chosen, choose] = useState(initial)
  const [pointed, point] = useState<string>()
  const [paths, setPaths] = useState<string[]>([])
  const [size, setSize] = useState({ width: 0, height: 0 })
  const board = useRef<HTMLDivElement>(null)
  const places = useRef(new Map<string, HTMLElement>())

  useLayoutEffect(() => {
    const element = board.current!
    function measure() {
      const origin = element.getBoundingClientRect()
      const box = (name: string) =>
        places.current.get(name)!.getBoundingClientRect()
      setSize({ width: origin.width, height: origin.height })
      setPaths(EDGES.map(([a, b]) => curve(box(a), box(b), origin)))
    }
    const observer = new ResizeObserver(measure)
    observer.observe(element)
    // Names change width when the typeface arrives, which need not resize the board.
    document.fonts.ready.then(measure)
    return () => observer.disconnect()
  }, [])

  const active = pointed ?? chosen
  const below = beneath(active)
  const theory = theories.get(active)!
  const onTop = above(active)

  return (
    <div className="grid gap-x-12 gap-y-8 lg:grid-cols-[minmax(0,1fr)_19rem]">
      <div
        ref={board}
        className="relative"
        onPointerLeave={() => point(undefined)}
      >
        <svg
          className="pointer-events-none absolute inset-0 fill-none"
          width={size.width}
          height={size.height}
          aria-hidden
        >
          {EDGES.map(([from], i) => {
            const lit = from === active || below.has(from)
            return (
              <path
                key={i}
                d={paths[i]}
                className={cn(
                  "transition-[stroke,opacity] duration-200",
                  lit ? "stroke-ring" : "stroke-border opacity-60"
                )}
                strokeWidth={lit ? 1.75 : 1}
              />
            )
          })}
        </svg>
        {layers.map((layer) => (
          <section
            key={layer.title}
            className="relative grid gap-x-4 gap-y-1 pb-7 last:pb-0 sm:grid-cols-[8.5rem_minmax(0,1fr)]"
          >
            <h3 className="pt-1 text-sm text-muted-foreground">
              {layer.title}
            </h3>
            <ul className="flex flex-wrap gap-x-1 gap-y-2.5">
              {layer.theories.map(({ name }) => (
                <li key={name}>
                  <button
                    ref={(element) => {
                      if (element) places.current.set(name, element)
                    }}
                    aria-pressed={name === chosen}
                    onClick={() => {
                      choose(name)
                      point(undefined)
                    }}
                    onPointerEnter={(event) =>
                      event.pointerType === "mouse" && point(name)
                    }
                    className={cn(
                      "rounded-md px-2 py-0.5 font-medium transition-colors focus-visible:outline-2 focus-visible:outline-ring",
                      name === active
                        ? "bg-violet text-background"
                        : below.has(name)
                          ? "bg-[color-mix(in_srgb,var(--ring)_20%,var(--background))] text-foreground"
                          : "bg-background text-foreground/75"
                    )}
                  >
                    {words(name)}
                  </button>
                </li>
              ))}
            </ul>
          </section>
        ))}
      </div>

      {/* Tall enough for nearly every theory, so the page stays still while reading the map. */}
      <div
        className="sticky bottom-0 self-start border-t bg-background py-5 lg:top-20 lg:bottom-auto lg:min-h-[30rem] lg:border-t-0 lg:py-0"
        aria-live="polite"
      >
        <h3 className="text-2xl font-bold tracking-tight first-letter:uppercase">
          {words(active)}
        </h3>
        <p className="mt-2 hidden leading-relaxed lg:block">{theory.state}</p>
        <dl className="mt-3 space-y-3 text-[0.9375rem] leading-relaxed [&_dt]:text-muted-foreground">
          <div className="hidden lg:block">
            <dt>Claims</dt>
            <dd>{theory.laws}</dd>
          </div>
          <div>
            <dt>Holds when</dt>
            <dd>{theory.holds}</dd>
          </div>
          <div>
            <dt>Rests on</dt>
            <dd>
              {theory.deeper.length ? (
                <Names of={theory.deeper} choose={choose} />
              ) : (
                "nothing deeper in the library"
              )}
            </dd>
          </div>
          {onTop.length > 0 && (
            <div className="hidden lg:block">
              <dt>Holds up</dt>
              <dd>
                <Names of={onTop} choose={choose} />
              </dd>
            </div>
          )}
        </dl>
        <a
          className="link mt-4 inline-block font-medium"
          href={to(`/library/${active}/`)}
        >
          Read {words(active)}
        </a>
      </div>
    </div>
  )
}
