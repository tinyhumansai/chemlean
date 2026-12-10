import { MenuIcon, XIcon } from "lucide-react"
import { type ReactNode, useState } from "react"

import { Discord } from "@/components/discord"
import { Logo } from "@/components/logo"
import { Search } from "@/components/search"
import { GITHUB, SECTIONS, to } from "@/lib/site"
import { cn } from "@/lib/utils"

const MAIN = [
  { title: "Learn", href: to("/learn/") },
  { title: "Reference", href: to("/reference/") },
  { title: "Library", href: to("/library/") },
  { title: "Experiments", href: to("/experiments/") },
  { title: "Playground", href: to("/play/") },
]

const quiet =
  "rounded-sm text-muted-foreground hover:text-foreground aria-[current=page]:font-medium aria-[current=page]:text-foreground"

function Bar({ path }: { path: string }) {
  const [open, setOpen] = useState(false)
  const links = [...MAIN, { title: "GitHub", href: GITHUB }].map(
    ({ title, href }) => (
      <a
        key={title}
        href={href}
        aria-current={path.startsWith(href) ? "page" : undefined}
        onClick={() => setOpen(false)}
        className={quiet}
      >
        {title}
      </a>
    )
  )
  return (
    <header className="sticky top-0 z-30 border-b bg-background">
      <div className="flex h-14 items-center gap-6 px-5 sm:px-8">
        <a
          href={to("/")}
          className="flex items-center gap-2 text-xl font-bold tracking-tight"
        >
          <Logo className="h-[1.6rem] text-violet" />
          Chemlean
        </a>
        <nav aria-label="Main" className="hidden flex-1 gap-5 lg:flex">
          {links.slice(0, MAIN.length)}
          <span className="ml-auto">{links.slice(MAIN.length)}</span>
        </nav>
        <div className="flex items-center gap-2 max-lg:ml-auto">
          <Search />
          <Discord className="h-9 px-3 text-[0.9375rem] max-sm:hidden">
            Discord
          </Discord>
          <button
            className="rounded-lg border p-2 lg:hidden"
            aria-expanded={open}
            aria-label={open ? "Close the menu" : "Open the menu"}
            onClick={() => setOpen(!open)}
          >
            {open ? (
              <XIcon className="size-[1.1rem]" />
            ) : (
              <MenuIcon className="size-[1.1rem]" />
            )}
          </button>
        </div>
      </div>
      {open && (
        <nav
          aria-label="Main"
          className="grid gap-3 border-t px-5 py-4 text-lg lg:hidden"
        >
          {links}
          <Discord className="mt-1 h-11 text-base sm:hidden">
            Join the Discord
          </Discord>
        </nav>
      )}
    </header>
  )
}

export function SiteLinks({ path }: { path: string }) {
  return SECTIONS.map(({ title, items }) => (
    <div key={title}>
      <h2 className="font-semibold">{title}</h2>
      <ul className="mt-2 space-y-1.5">
        {items.map((item) => (
          <li key={item.title}>
            <a
              href={item.href}
              aria-current={path === item.href ? "page" : undefined}
              className={quiet}
            >
              {item.title}
            </a>
          </li>
        ))}
      </ul>
    </div>
  ))
}

export function Layout({
  path,
  bare,
  children,
}: {
  path: string
  /** Leave out the footer, for a page that fills the window. */
  bare?: boolean
  children: ReactNode
}) {
  return (
    <div className={cn("flex min-h-screen flex-col", bare && "lg:h-screen")}>
      <a
        href="#main"
        className="sr-only focus:not-sr-only focus:absolute focus:z-50 focus:bg-background focus:p-3"
      >
        Skip to the content
      </a>
      <Bar path={path} />
      <main id="main" className="flex min-h-0 flex-1 flex-col">
        {children}
      </main>
      {!bare && (
        <footer className="mt-24 border-t">
          <nav
            aria-label="All pages"
            className="mx-auto grid max-w-6xl grid-cols-2 gap-x-6 gap-y-10 px-5 py-12 text-[0.9375rem] sm:px-8 md:grid-cols-4"
          >
            <SiteLinks path={path} />
          </nav>
          <p className="mx-auto max-w-6xl px-5 pb-10 text-sm text-muted-foreground sm:px-8">
            Chemlean is made by{" "}
            <a className="link" href="https://github.com/tinyhumansai">
              TinyHumans
            </a>{" "}
            and everyone who joins in. Its code is free under the GPL 3.0.
          </p>
        </footer>
      )}
    </div>
  )
}
