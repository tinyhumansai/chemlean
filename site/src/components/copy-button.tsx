import { CheckIcon, CopyIcon } from "lucide-react"

import { Button } from "@/components/ui/button"
import { useCopy } from "@/lib/copy"

export function CopyButton({ text, label }: { text: string; label: string }) {
  const { status, copy } = useCopy(text)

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
