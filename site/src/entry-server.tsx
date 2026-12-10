/** Draws each page as HTML when the site is built, for readers and agents without JavaScript. */

import { StrictMode } from "react"
import { renderToString } from "react-dom/server"
import repository from "virtual:repository"

import { App, show } from "@/app"
import { to } from "@/lib/site"
import { experiments } from "@/lib/world"
import { missing, pageTitle, type Route, routes } from "@/routes"

type Art = "molecules" | "cloud" | "orbit"

const ART: Record<string, Art> = {
  particles: "cloud",
  quantum: "cloud",
  nuclei: "cloud",
  atoms: "cloud",
  motion: "orbit",
  cosmos: "orbit",
}

/** The folder of the library that a program is in, or that an experiment mostly rests on. */
function layerOf(path: string): string | undefined {
  const [, section, name] = path.split("/")
  const wanted = section === "experiments" ? experiments.get(name) : [name]
  const folders = (wanted ?? []).map(
    (program) =>
      repository.library
        .find((known) => known.name === program)
        ?.file.split("/")[2]
  )
  return folders.find((folder) => folder && folder in ART)
}

const SECTIONS: Record<string, string> = {
  library: "Library",
  experiments: "Experiments",
  research: "Research",
  decisions: "Decisions",
}

/** What the picture for a shared link shows. */
function cardOf({ path, title, about }: Route) {
  const [, section, name] = path.split("/")
  return {
    heading:
      path === "/" ? "A programming language to understand our world" : title,
    about:
      path === "/"
        ? "Write down chemistry, physics, or quantum mechanics, and Chemlean checks whether it holds."
        : about,
    section: name ? SECTIONS[section] : undefined,
    art: ART[layerOf(path) ?? ""] ?? "molecules",
  }
}

export const pages = [...routes, missing].map((route) => ({
  path: route.path,
  title: pageTitle(route),
  name: route.title,
  about: route.about,
  card: cardOf(route),
  render: async () =>
    renderToString(
      <StrictMode>
        <App first={await show(to(route.path))} />
      </StrictMode>
    ),
}))
