import { MinusIcon, PlusIcon } from "lucide-react"
import { Fragment, useState } from "react"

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

const MOST = 9

// The usual colours for drawing atoms: carbon dark, hydrogen white, oxygen red.
const ATOM = {
  C: "bg-[#2a2a30]",
  H: "bg-white",
  O: "bg-[#e5484d]",
}
const NAMES = { C: "Carbon", H: "Hydrogen", O: "Oxygen" }

function Atoms({
  element,
  count,
}: {
  element: keyof typeof ATOM
  count: number
}) {
  return (
    <div className="flex flex-wrap content-start gap-1" aria-hidden>
      {Array.from({ length: count }, (_, i) => (
        <span
          key={i}
          className={cn(
            "size-3 rounded-full ring-1 ring-current/45 sm:size-3.5",
            ATOM[element]
          )}
        />
      ))}
    </div>
  )
}

function Stepper({
  formula,
  value,
  onChange,
}: {
  formula: string
  value: number
  onChange: (value: number) => void
}) {
  const style =
    "size-9 rounded-full border-current/35 bg-transparent hover:bg-current/10 hover:text-current"
  return (
    <div
      role="group"
      aria-label={`Coefficient of ${formula}`}
      className="flex flex-col items-center gap-2 sm:gap-3"
    >
      <p className="text-3xl font-semibold tabular-nums sm:text-5xl">
        <span className="mr-[0.15em]">{value}</span>
        <Formula>{formula}</Formula>
      </p>
      <div className="flex gap-1.5">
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
    </div>
  )
}

export function Balancer() {
  const [coefficients, setCoefficients] = useState(UNBALANCED)
  const { reaction, tally, problems, balanced } = inspect(coefficients)

  return (
    <header
      className={cn(
        "transition-colors duration-700",
        balanced ? "bg-clear text-foreground" : "bg-violet text-white"
      )}
    >
      <div className="mx-auto max-w-6xl px-5 pt-6 pb-12 sm:px-8 sm:pb-16">
        <div className="flex items-center justify-between">
          <span className="text-lg font-bold">Chemlean</span>
          <a
            href="https://github.com/tinyhumansai/chemlean"
            className="rounded-sm underline decoration-current/40 underline-offset-4 hover:decoration-current"
          >
            GitHub
          </a>
        </div>

        <h1 className="mt-12 max-w-4xl text-4xl leading-[1.05] font-bold tracking-tight text-balance sm:mt-16 sm:text-[3.5rem]">
          A simple, agent-friendly programming language to understand our world
        </h1>
        <p className="mt-5 max-w-xl text-lg leading-relaxed">
          Specialized for chemistry, physics, and quantum mechanics.
        </p>
        <p className="mt-8 max-w-xl text-lg leading-relaxed">
          Write down a reaction and Chemlean checks it. This one burns methane.
          Change the coefficients until it balances.
        </p>

        {/* Two groups, so that a narrow screen breaks the line at the arrow. */}
        <div className="mt-10 flex flex-wrap gap-x-4 gap-y-6 sm:gap-x-7">
          {[REACTANTS, PRODUCTS].map((side, s) => (
            <div key={s} className="flex items-start gap-x-4 sm:gap-x-7">
              {side.map(({ formula }, t) => {
                const i = s * REACTANTS.length + t
                return (
                  <Fragment key={formula}>
                    {i > 0 && (
                      <span className="text-3xl sm:text-5xl" aria-hidden>
                        {t === 0 ? "→" : "+"}
                      </span>
                    )}
                    <Stepper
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

        <div className="mt-10 grid gap-8 lg:grid-cols-2 lg:gap-14">
          <table className="w-full table-fixed self-start text-left">
            <caption className="sr-only">Atoms on each side</caption>
            <thead>
              <tr>
                <th scope="col" className="w-24 pb-2 sm:w-28">
                  <span className="sr-only">Element</span>
                </th>
                <th scope="col" className="pb-2 font-medium">
                  Left
                </th>
                <th scope="col" className="pb-2 font-medium">
                  Right
                </th>
              </tr>
            </thead>
            <tbody>
              {tally.map(({ element, left, right }) => (
                <tr key={element} className="border-t border-current/20">
                  <th scope="row" className="py-3 align-top font-medium">
                    {NAMES[element]}
                  </th>
                  {[left, right].map((count, side) => (
                    <td key={side} className="py-3 pr-3 align-top">
                      <div className="flex gap-2.5">
                        <span
                          className={cn(
                            "w-5 shrink-0 tabular-nums",
                            left !== right && "font-bold"
                          )}
                        >
                          {count}
                        </span>
                        <span className="pt-1">
                          <Atoms element={element} count={count} />
                        </span>
                      </div>
                    </td>
                  ))}
                </tr>
              ))}
            </tbody>
          </table>

          <div className="min-w-0">
            <div className="rounded-lg bg-white p-4 font-mono text-sm leading-relaxed text-foreground sm:p-5">
              <p className="break-words">
                burn = reaction(
                <span className="text-violet">"{reaction}"</span>)
              </p>
              {/* Tall enough for three problems, so the page never jumps. */}
              <p
                aria-live="polite"
                className={cn(
                  "mt-4 min-h-[9.5em] border-t pt-4 whitespace-pre-wrap sm:min-h-[6.5em]",
                  balanced ? "text-copper" : "text-lithium"
                )}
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
                "mt-4 h-10 px-4 text-base",
                !balanced && "bg-white text-violet hover:bg-white/85"
              )}
              onClick={() => setCoefficients(balanced ? UNBALANCED : BALANCED)}
            >
              {balanced ? "Start again" : "Balance it for me"}
            </Button>
          </div>
        </div>
      </div>
    </header>
  )
}
