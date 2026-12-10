/** Draws each page as HTML when the site is built, for readers and agents without JavaScript. */

import { StrictMode } from "react"
import { renderToString } from "react-dom/server"

import { App, show } from "@/app"
import { to } from "@/lib/site"
import { missing, pageTitle, routes } from "@/routes"

export const pages = [...routes, missing].map((route) => ({
  path: route.path,
  title: pageTitle(route),
  about: route.about,
  render: async () =>
    renderToString(
      <StrictMode>
        <App first={await show(to(route.path))} />
      </StrictMode>
    ),
}))
