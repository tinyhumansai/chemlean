import type { ReactNode } from "react"

import { Balancer } from "@/components/balancer"
import { Code } from "@/components/code"
import { CopyButton } from "@/components/copy-button"
import { Reference } from "@/components/reference"
import { Tabs, TabsContent, TabsList, TabsTrigger } from "@/components/ui/tabs"
import { headings, slug } from "@/lib/reference"

const CHECK = "uvx chemlean"

const FIRST_PROGRAM = `from chemlean import *

hydrogen = molecule(H * 2)
oxygen = molecule(O * 2)
water = molecule(H * 2 + O)

burn = reaction(2 * hydrogen + oxygen >> 2 * water)

assert mass(water) == exact("18.015")


@main
def burn_hydrogen():
    print(burn)
`

const PROMPT = `Write a Chemlean program for the science I describe.

First read the language reference: https://tinyhumansai.github.io/chemlean/llms.txt

Save the program as a file ending in .chem.py, then check it:

${CHECK} file.chem.py

Each problem is printed as "file:line: error: message", and the exit code is 1. Fix the program until the check passes. Do not delete a theorem or weaken it to make it pass. If something I asked for is false, tell me.`

const EXAMPLES = Object.entries(
  import.meta.glob<string>(
    ["../../examples/*.chem.py", "../../examples/experiments/*.chem.py"],
    {
      eager: true,
      query: "?raw",
      import: "default",
    }
  )
).map(([path, source]) => ({ name: path.split("/").at(-1)!, source }))

const SECTIONS = [
  { id: "start", title: "Run a program" },
  { id: "examples", title: "Examples" },
  { id: "language", title: "The language" },
  { id: "agents", title: "Use it with an agent" },
]

function Section({ id, children }: { id: string; children: ReactNode }) {
  const { title } = SECTIONS.find((section) => section.id === id)!
  return (
    <section id={id} aria-labelledby={`${id}-title`} className="mb-20">
      <h2
        id={`${id}-title`}
        className="mb-5 text-3xl font-bold tracking-tight text-balance"
      >
        {title}
      </h2>
      {children}
    </section>
  )
}

function Navigation() {
  const link =
    "block rounded-sm py-1 text-muted-foreground hover:text-foreground"
  return (
    <nav aria-label="Sections" className="self-start lg:sticky lg:top-8">
      <ul className="flex flex-wrap gap-x-5 lg:block">
        {SECTIONS.map(({ id, title }) => (
          <li key={id}>
            <a href={`#${id}`} className={link}>
              {title}
            </a>
            {id === "language" && (
              <ul className="hidden pl-4 lg:block">
                {headings.map((heading) => (
                  <li key={heading}>
                    <a href={`#${slug(heading)}`} className={link}>
                      {heading}
                    </a>
                  </li>
                ))}
              </ul>
            )}
          </li>
        ))}
      </ul>
    </nav>
  )
}

export default function App() {
  return (
    <>
      <Balancer />
      <div className="mx-auto grid max-w-6xl gap-10 px-5 py-12 sm:px-8 lg:grid-cols-[13rem_minmax(0,1fr)] lg:gap-16 lg:py-20">
        <Navigation />
        <main className="max-w-[44rem] min-w-0 text-[1.0625rem] leading-relaxed">
          <Section id="start">
            <p>
              A program is a Python file whose name ends in <C>.chem.py</C>.
              Save this one as <C>water.chem.py</C>:
            </p>
            <div className="my-5">
              <Code python>{FIRST_PROGRAM}</Code>
            </div>
            <p>
              Then check it. You need{" "}
              <A href="https://docs.astral.sh/uv/">uv</A>, which fetches
              Chemlean for you:
            </p>
            <div className="my-5">
              <Code>{`${CHECK} water.chem.py`}</Code>
            </div>
            <div className="my-5">
              <Code>
                {
                  "2 H2 + O2 -> 2 H2O\nwater.chem.py: ok (1 assertions, 0 theorems)"
                }
              </Code>
            </div>
            <p>
              <C>@main</C> marks where the program starts. It runs last, and
              only if everything else holds.
            </p>
            <p className="mt-4">
              The check fails if a reaction does not balance or a theorem is
              false. Checking a program runs it as Python, so only check
              programs you trust.
            </p>
            <p className="mt-4">
              Theorems are checked by exact calculation, so each one is about
              the particular species, amounts, and steps it names. Chemlean does
              not prove statements about every reaction, and it does not know
              whether a balanced reaction really happens.
            </p>
          </Section>

          <Section id="examples">
            <Tabs defaultValue={EXAMPLES[0].name}>
              <TabsList className="max-w-full flex-wrap justify-start group-data-horizontal/tabs:h-auto">
                {EXAMPLES.map(({ name }) => (
                  <TabsTrigger
                    key={name}
                    value={name}
                    className="h-8 flex-none px-3"
                  >
                    {name.replace(".chem.py", "").replaceAll("_", " ")}
                  </TabsTrigger>
                ))}
              </TabsList>
              {EXAMPLES.map(({ name, source }) => (
                <TabsContent key={name} value={name} className="mt-2 min-w-0">
                  <Code python>{source}</Code>
                </TabsContent>
              ))}
            </Tabs>
          </Section>

          <Section id="language">
            <Reference />
          </Section>

          <Section id="agents">
            <p>
              Chemlean is small enough for an agent to learn from one page, and
              its checker tells the agent what to fix.
            </p>
            <ul className="my-4 list-disc space-y-2 pl-5">
              <li>
                The reference and the examples are in one plain-text file,{" "}
                <A href={`${import.meta.env.BASE_URL}llms.txt`}>llms.txt</A>.
              </li>
              <li>
                Every false theorem is reported in one run, with its file and
                line.
              </li>
              <li>
                An unbalanced reaction is reported with the count of each
                element that is off.
              </li>
            </ul>
            <p className="mb-5">
              Give your agent this prompt, followed by the science you want
              checked:
            </p>
            <div className="mb-4 rounded-lg border bg-card p-4 text-base [overflow-wrap:anywhere] whitespace-pre-wrap">
              {PROMPT}
            </div>
            <CopyButton text={PROMPT} label="Copy prompt" />
          </Section>
        </main>
      </div>
    </>
  )
}

function C({ children }: { children: string }) {
  return (
    <code className="rounded bg-muted px-1 py-0.5 font-mono text-[0.9em]">
      {children}
    </code>
  )
}

function A({ href, children }: { href: string; children: string }) {
  return (
    <a
      href={href}
      className="rounded-sm text-violet underline decoration-violet/40 underline-offset-4 hover:decoration-violet"
    >
      {children}
    </a>
  )
}
