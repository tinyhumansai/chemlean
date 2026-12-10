import { type ReactNode, useEffect, useState } from "react"

import { Layout } from "@/components/layout"
import { pageTitle, type Route, routeFor } from "@/routes"

export type Shown = { address: string; route: Route; page: ReactNode }

export async function show(address: string): Promise<Shown> {
  const route = routeFor(address)
  return { address, route, page: await route.load(address) }
}

/** A link within the site that a plain click should open without loading a new document. */
function internalLink(event: MouseEvent): URL | undefined {
  const link = (event.target as Element).closest("a")
  if (
    !link ||
    event.defaultPrevented ||
    event.button !== 0 ||
    event.metaKey ||
    event.ctrlKey ||
    event.shiftKey ||
    event.altKey ||
    link.target
  )
    return
  const url = new URL(link.href)
  const here =
    url.origin === location.origin &&
    url.pathname.startsWith(import.meta.env.BASE_URL) &&
    url.pathname.endsWith("/")
  // The browser itself follows links within the page that is open.
  return here && (url.pathname !== location.pathname || !url.hash)
    ? url
    : undefined
}

export function App({ first }: { first: Shown }) {
  const [shown, setShown] = useState(first)

  useEffect(() => {
    let asked = 0
    let path = location.pathname

    async function open(url: URL, scroll: boolean) {
      const turn = ++asked
      try {
        const next = await show(url.pathname)
        if (turn !== asked) return
        if (scroll) history.pushState(null, "", url)
        path = url.pathname
        setShown(next)
        document.title = pageTitle(next.route)
        // Once the new page is there: to the part that was asked for, or to the top.
        requestAnimationFrame(() => {
          const part = document.getElementById(
            decodeURIComponent(url.hash.slice(1))
          )
          if (url.hash && part) part.scrollIntoView({ behavior: "instant" })
          else if (scroll) scrollTo({ top: 0, behavior: "instant" })
        })
      } catch {
        // A newer version of the site may have replaced these files, so ask the server.
        location.assign(url)
      }
    }

    function onClick(event: MouseEvent) {
      const url = internalLink(event)
      if (!url) return
      event.preventDefault()
      void open(url, true)
    }
    function onPop() {
      // Moving between the parts of one page needs no new one.
      if (location.pathname !== path) void open(new URL(location.href), false)
    }
    document.addEventListener("click", onClick)
    addEventListener("popstate", onPop)
    return () => {
      document.removeEventListener("click", onClick)
      removeEventListener("popstate", onPop)
    }
  }, [])

  return (
    <Layout path={shown.address} bare={shown.route.bare}>
      {shown.page}
    </Layout>
  )
}
