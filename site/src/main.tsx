import { StrictMode } from "react"
import { createRoot, hydrateRoot } from "react-dom/client"

import "./index.css"
import { App, show } from "./app.tsx"

const root = document.getElementById("root")!
const address = location.pathname.endsWith("/")
  ? location.pathname
  : `${location.pathname}/`
const app = (
  <StrictMode>
    <App first={await show(address)} />
  </StrictMode>
)

// The published pages already hold their text. The development server sends an empty one.
if (root.hasChildNodes()) hydrateRoot(root, app)
else createRoot(root).render(app)
