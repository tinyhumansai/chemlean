import { useMemo } from "react"

import { Docs } from "@/components/docs"
import { Document } from "@/components/markdown"
import { headings } from "@/lib/markdown"
import { GITHUB } from "@/lib/site"

export default function DocumentPage({
  path,
  title,
  file,
  source,
}: {
  path: string
  title: string
  file: string
  source: string
}) {
  const parts = useMemo(() => headings(source), [source])
  return (
    <Docs
      path={path}
      title={title}
      headings={parts}
      source={`${GITHUB}/edit/main/${file}`}
    >
      <Document source={source} file={file} />
    </Docs>
  )
}
