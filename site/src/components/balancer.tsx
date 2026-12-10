import { MinusIcon, PlusIcon } from "lucide-react"
import { Fragment, type ReactNode, useEffect, useRef, useState } from "react"

import { Formula } from "@/components/formula"
import { Button } from "@/components/ui/button"
import {
  BALANCED,
  inspect,
  PRODUCTS,
  REACTANTS,
  UNBALANCED,
} from "@/lib/balance"
import { openStage, type Stage } from "@/lib/stage"
import { cn } from "@/lib/utils"

const MOST = 6

function Molecules({
  coefficients,
  balanced,
}: {
  coefficients: number[]
  balanced: boolean
}) {
  const canvas = useRef<HTMLCanvasElement>(null)
  const stage = useRef<Stage>(null)

  useEffect(() => {
    const opened = openStage(canvas.current!)
    stage.current = opened
    return () => opened.close()
  }, [])

  useEffect(() => {
    stage.current!.set(coefficients, balanced)
  }, [coefficients, balanced])

  return (
    <canvas
      ref={canvas}
      className="block size-full"
      role="img"
      aria-label={
        balanced
          ? "Every atom has found a place in carbon dioxide and water"
          : "Methane and oxygen, beside empty outlines of carbon dioxide and water"
      }
    />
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
      <p className="text-3xl font-semibold whitespace-nowrap tabular-nums sm:text-5xl">
        <span className="mr-[0.15em]">{value}</span>
        <Formula>{formula}</Formula>
      </p>
      <div className="mt-3 flex gap-1.5">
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

/** A reaction to balance by hand. The solution is violet until it does. */
export function Balancer({ children }: { children: ReactNode }) {
  const [coefficients, setCoefficients] = useState(UNBALANCED)
  const { code, reaction, problems, balanced } = inspect(coefficients)

  return (
    <section className="hero" data-clear={balanced}>
      <div className="mx-auto grid max-w-[80rem] px-5 pt-12 sm:px-8 lg:grid-cols-[minmax(0,10fr)_minmax(0,11fr)] lg:pt-10">
        <div className="self-center">{children}</div>
        <div className="h-72 max-lg:-mx-5 max-lg:mt-6 sm:h-96 lg:-mr-8 lg:h-[27rem]">
          <Molecules coefficients={coefficients} balanced={balanced} />
        </div>
      </div>

      <div className="mx-auto flex max-w-[80rem] flex-wrap items-center justify-between gap-x-8 gap-y-7 px-5 pt-5 pb-8 sm:px-8">
        {/* Two groups, so that a narrow screen breaks the line at the arrow. */}
        <div className="flex flex-wrap gap-x-4 gap-y-6 sm:gap-x-7">
          {[REACTANTS, PRODUCTS].map((side, s) => (
            <div key={s} className="flex items-start gap-x-4 sm:gap-x-7">
              {side.map(({ formula }, t) => {
                const i = s * REACTANTS.length + t
                return (
                  <Fragment key={formula}>
                    {i > 0 && (
                      <span
                        className="text-3xl opacity-60 sm:text-5xl"
                        aria-hidden
                      >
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
        <Button
          className={cn(
            "h-12 px-6 text-base",
            balanced
              ? "bg-[#4f1263] text-white hover:bg-[#4f1263]/85"
              : "bg-white text-[#4f1263] hover:bg-white/85"
          )}
          onClick={() => setCoefficients(balanced ? UNBALANCED : BALANCED)}
        >
          {balanced ? "Start again" : "Balance it for me"}
        </Button>
      </div>

      <div className="hero-says">
        <div className="mx-auto grid max-w-[80rem] gap-x-12 gap-y-2 px-5 py-5 font-mono text-sm leading-relaxed sm:px-8 lg:grid-cols-2">
          <p className="break-words opacity-75">burn = reaction({code})</p>
          {/* Tall enough for three problems, so the page never jumps. */}
          <p
            aria-live="polite"
            className="min-h-[8em] whitespace-pre-wrap sm:min-h-[6.5em]"
          >
            {balanced
              ? "burn.chem.py: ok (0 theorems)"
              : [
                  `burn.chem.py:3: error: not balanced: ${reaction}`,
                  ...problems,
                ].join("\n")}
          </p>
        </div>
      </div>
    </section>
  )
}
