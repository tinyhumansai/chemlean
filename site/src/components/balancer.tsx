import { MinusIcon, PlusIcon } from "lucide-react"
import { Fragment, type ReactNode, useState } from "react"

import { Formula } from "@/components/formula"
import { Button } from "@/components/ui/button"
import {
  BALANCED,
  inspect,
  PRODUCTS,
  REACTANTS,
  UNBALANCED,
} from "@/lib/balance"
import { cn } from "@/lib/utils"

const MOST = 6

// The usual colours for drawing atoms: carbon dark, hydrogen white, oxygen red.
const FILL = { C: "#2a2a30", H: "#ffffff", O: "#e5484d" }

/** Each atom as its element, its place, and its size, from back to front. */
const DRAWINGS: Record<string, [keyof typeof FILL, number, number, number][]> =
  {
    CH4: [
      ["H", 20, 7, 6],
      ["H", 7, 27, 6],
      ["C", 20, 21, 10],
      ["H", 33, 27, 6],
      ["H", 18, 32, 6],
    ],
    O2: [
      ["O", 13, 20, 9],
      ["O", 27, 20, 9],
    ],
    CO2: [
      ["O", 7, 20, 7],
      ["O", 33, 20, 7],
      ["C", 20, 20, 8.5],
    ],
    H2O: [
      ["O", 20, 16, 10],
      ["H", 10, 25, 6],
      ["H", 30, 25, 6],
    ],
  }

function Molecules({ formula, count }: { formula: string; count: number }) {
  return (
    <div
      className="grid w-[5.5rem] grid-cols-2 content-start gap-1 sm:w-[10.5rem] sm:grid-cols-3"
      aria-hidden
    >
      {Array.from({ length: count }, (_, i) => (
        <svg
          key={i}
          viewBox="0 0 40 40"
          className="animate-in zoom-in-50 fade-in w-full duration-300"
        >
          {DRAWINGS[formula].map(([element, x, y, size], k) => (
            <circle
              key={k}
              cx={x}
              cy={y}
              r={size}
              fill={FILL[element]}
              stroke="#1e1027"
              strokeWidth={0.8}
            />
          ))}
        </svg>
      ))}
    </div>
  )
}

function Term({
  formula,
  value,
  onChange,
}: {
  formula: string
  value: number
  onChange: (value: number) => void
}) {
  const style =
    "size-9 rounded-full border-current/35 bg-transparent hover:bg-current/10 hover:text-current dark:border-current/35 dark:bg-transparent dark:hover:bg-current/10"
  return (
    <div role="group" aria-label={`Coefficient of ${formula}`}>
      <p className="text-3xl font-semibold tabular-nums sm:text-5xl">
        <span className="mr-[0.15em]">{value}</span>
        <Formula>{formula}</Formula>
      </p>
      <div className="mt-3 mb-4 flex gap-1.5">
        <Button
          variant="outline"
          size="icon"
          className={style}
          aria-label={`Fewer ${formula}`}
          disabled={value === 1}
          onClick={() => onChange(value - 1)}
        >
          <MinusIcon />
        </Button>
        <Button
          variant="outline"
          size="icon"
          className={style}
          aria-label={`More ${formula}`}
          disabled={value === MOST}
          onClick={() => onChange(value + 1)}
        >
          <PlusIcon />
        </Button>
      </div>
      <Molecules formula={formula} count={value} />
    </div>
  )
}

/** A reaction to balance by hand. The page is violet until it does. */
export function Balancer({ children }: { children: ReactNode }) {
  const [coefficients, setCoefficients] = useState(UNBALANCED)
  const { code, reaction, problems, balanced } = inspect(coefficients)

  return (
    <section className="solution" data-clear={balanced}>
      <div className="mx-auto max-w-6xl px-5 pt-12 pb-10 sm:px-8 sm:pt-16">
        {children}
        {/* Two groups, so that a narrow screen breaks the line at the arrow. */}
        <div className="mt-10 flex flex-wrap gap-x-4 gap-y-6 sm:gap-x-6">
          {[REACTANTS, PRODUCTS].map((side, s) => (
            <div key={s} className="flex items-start gap-x-4 sm:gap-x-6">
              {side.map(({ formula }, t) => {
                const i = s * REACTANTS.length + t
                return (
                  <Fragment key={formula}>
                    {i > 0 && (
                      <span className="text-3xl sm:text-5xl" aria-hidden>
                        {t === 0 ? "→" : "+"}
                      </span>
                    )}
                    <Term
                      formula={formula}
                      value={coefficients[i]}
                      onChange={(value) =>
                        setCoefficients(coefficients.with(i, value))
                      }
                    />
                  </Fragment>
                )
              })}
            </div>
          ))}
        </div>

        <div className="mt-8 grid items-end gap-x-10 gap-y-5 border-t border-current/20 pt-5 lg:grid-cols-[minmax(0,1fr)_auto]">
          <div className="font-mono text-sm leading-relaxed">
            <p className="break-words opacity-80">burn = reaction({code})</p>
            {/* Tall enough for three problems, so the page never jumps. */}
            <p
              aria-live="polite"
              className="mt-2 min-h-[8em] whitespace-pre-wrap sm:min-h-[6.5em]"
            >
              {balanced
                ? "burn.chem.py: ok (0 theorems)"
                : [
                    `burn.chem.py:3: error: not balanced: ${reaction}`,
                    ...problems,
                  ].join("\n")}
            </p>
          </div>
          <Button
            className={cn(
              "h-10 justify-self-start px-4 text-base",
              balanced
                ? "bg-[#4f1263] text-white hover:bg-[#4f1263]/85"
                : "bg-white text-[#4f1263] hover:bg-white/85"
            )}
            onClick={() => setCoefficients(balanced ? UNBALANCED : BALANCED)}
          >
            {balanced ? "Start again" : "Balance it for me"}
          </Button>
        </div>
      </div>
    </section>
  )
}
