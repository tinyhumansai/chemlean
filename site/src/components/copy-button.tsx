import { CheckIcon, CopyIcon } from "lucide-react"
import { useState } from "react"

import { Button } from "@/components/ui/button"

export function CopyButton({ text, label }: { text: string; label: string }) {
  const [status, setStatus] = useState<"ready" | "copied" | "failed">("ready")

  async function copy() {
    try {
      await navigator.clipboard.writeText(text)
      setStatus("copied")
    } catch {
      setStatus("failed")
    }
    setTimeout(() => setStatus("ready"), 2500)
  }

  return (
    <Button className="h-10 px-4 text-base" onClick={copy}>
      {status === "copied" ? <CheckIcon /> : <CopyIcon />}
      <span aria-live="polite">
        {status === "copied"
          ? "Copied"
          : status === "failed"
            ? "Could not copy. Select the text instead"
            : label}
      </span>
    </Button>
  )
}
