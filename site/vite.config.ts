import { readdirSync, readFileSync } from "node:fs"
import { resolve } from "node:path"
import tailwindcss from "@tailwindcss/vite"
import react from "@vitejs/plugin-react"
import { defineConfig, type Plugin } from "vite"

const repository = resolve(import.meta.dirname, "..")

/** Publishes the language reference, the world map, and the examples as one plain-text file. */
function llmsTxt(): Plugin {
  return {
    name: "llms-txt",
    apply: "build",
    generateBundle() {
      const reference = readFileSync(
        resolve(repository, "docs/specs/language.md"),
        "utf8"
      )
      const world = readFileSync(
        resolve(repository, "docs/specs/world.md"),
        "utf8"
      )
      const folder = resolve(repository, "examples")
      const examples = readdirSync(folder, { recursive: true, encoding: "utf8" })
        .filter((name) => name.endsWith(".chem.py"))
        .sort()
        .map((name) => {
          const source = readFileSync(resolve(folder, name), "utf8").trim()
          return `### ${name}\n\n\`\`\`python\n${source}\n\`\`\`\n`
        })
      const start = reference.indexOf("## Programs")
      if (start < 0) this.error("language.md has no '## Programs' heading")
      const map = world.indexOf("## How to read it")
      if (map < 0) this.error("world.md has no '## How to read it' heading")
      this.emitFile({
        type: "asset",
        fileName: "llms.txt",
        source: [
          "# Chemlean\n",
          "> A simple, agent-friendly programming language to understand our world. Specialized for chemistry, physics, and quantum mechanics.\n",
          "Programs are Python files.\n",
          "Check a program with this command:\n",
          "```sh\nuvx --from git+https://github.com/tinyhumansai/chemlean chemlean file.chem.py\n```\n",
          reference.slice(start),
          "# The library\n",
          world.slice(map),
          "## Examples\n",
          ...examples,
        ].join("\n"),
      })
    },
  }
}

// https://vite.dev/config/
export default defineConfig({
  base: "/chemlean/",
  plugins: [react(), tailwindcss(), llmsTxt()],
  resolve: {
    alias: {
      "@": resolve(import.meta.dirname, "./src"),
    },
  },
  // The reference and the examples are imported from the rest of the repository.
  server: { fs: { allow: [repository] } },
})
