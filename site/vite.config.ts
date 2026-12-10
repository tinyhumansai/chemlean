import { resolve } from "node:path"
import tailwindcss from "@tailwindcss/vite"
import react from "@vitejs/plugin-react"
import { defineConfig } from "vite"

import { repository, repositoryPlugin } from "./plugins/repository.ts"

// https://vite.dev/config/
export default defineConfig({
  base: "/chemlean/",
  plugins: [react(), tailwindcss(), repositoryPlugin()],
  resolve: {
    alias: {
      "@": resolve(import.meta.dirname, "./src"),
    },
  },
  worker: { format: "es" },
  // Documents and programs are imported from the rest of the repository.
  server: { fs: { allow: [repository] } },
})
