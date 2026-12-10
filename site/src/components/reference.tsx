import Markdown, { type Components } from "react-markdown"
import remarkGfm from "remark-gfm"

import {
  Table,
  TableBody,
  TableCell,
  TableHead,
  TableHeader,
  TableRow,
} from "@/components/ui/table"
import { reference, slug } from "@/lib/reference"

const components: Components = {
  h2: ({ children }) => (
    <h3 id={slug(String(children))} className="mt-12 mb-3 text-xl font-bold">
      {children}
    </h3>
  ),
  p: ({ children }) => <p className="my-4">{children}</p>,
  ul: ({ children }) => (
    <ul className="my-4 list-disc space-y-2 pl-5">{children}</ul>
  ),
  code: ({ children }) => (
    <code className="rounded bg-muted px-1 py-0.5 font-mono text-[0.9em]">
      {children}
    </code>
  ),
  table: ({ children }) => (
    <div className="my-5">
      <Table className="text-base">{children}</Table>
    </div>
  ),
  thead: ({ children }) => <TableHeader>{children}</TableHeader>,
  tbody: ({ children }) => <TableBody>{children}</TableBody>,
  tr: ({ children }) => <TableRow>{children}</TableRow>,
  th: ({ children }) => <TableHead className="pl-0">{children}</TableHead>,
  td: ({ children }) => (
    <TableCell className="py-3 pr-4 pl-0 align-top whitespace-normal">
      {children}
    </TableCell>
  ),
}

export function Reference() {
  return (
    <Markdown remarkPlugins={[remarkGfm]} components={components}>
      {reference}
    </Markdown>
  )
}
