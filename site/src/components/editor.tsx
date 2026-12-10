import { defaultKeymap, history, historyKeymap } from "@codemirror/commands"
import { pythonLanguage } from "@codemirror/lang-python"
import {
  bracketMatching,
  indentOnInput,
  indentUnit,
  syntaxHighlighting,
} from "@codemirror/language"
import { EditorState, StateEffect, StateField } from "@codemirror/state"
import {
  Decoration,
  type DecorationSet,
  drawSelection,
  EditorView,
  keymap,
  lineNumbers,
} from "@codemirror/view"
import { styleTags, tagHighlighter, tags } from "@lezer/highlight"
import { useEffect, useRef } from "react"

const highlighter = tagHighlighter([
  { tag: tags.comment, class: "tok-comment" },
  { tag: tags.string, class: "tok-string" },
  { tag: tags.number, class: "tok-number" },
  { tag: tags.meta, class: "tok-mark" },
  { tag: [tags.keyword, tags.bool, tags.null], class: "tok-word" },
])

/** Python, with the name of a decorator such as `@theorem` in the colour of its `@`. */
const program = pythonLanguage.configure({
  props: [styleTags({ "Decorator/VariableName": tags.meta })],
})

const markLines = StateEffect.define<number[]>()

/** The lines with problems, until the program is changed. */
const marked = StateField.define<DecorationSet>({
  create: () => Decoration.none,
  update(lines, change) {
    for (const effect of change.effects)
      if (effect.is(markLines))
        return Decoration.set(
          [...new Set(effect.value)]
            .filter((line) => line >= 1 && line <= change.state.doc.lines)
            .sort((a, b) => a - b)
            .map((line) =>
              Decoration.line({ class: "cm-problem" }).range(
                change.state.doc.line(line).from
              )
            )
        )
    return change.docChanged ? Decoration.none : lines
  },
  provide: (field) => EditorView.decorations.from(field),
})

export type EditorProps = {
  value: string
  onChange(value: string): void
  onCheck(): void
  problemLines: number[]
  numbered: boolean
}

export default function Editor({
  value,
  onChange,
  onCheck,
  problemLines,
  numbered,
}: EditorProps) {
  const place = useRef<HTMLDivElement>(null)
  const view = useRef<EditorView>(null)
  const latest = useRef({ value, onChange, onCheck })

  useEffect(() => {
    latest.current = { value, onChange, onCheck }
  })

  useEffect(() => {
    const editor = new EditorView({
      parent: place.current!,
      state: EditorState.create({
        doc: latest.current.value,
        extensions: [
          keymap.of([
            {
              key: "Mod-Enter",
              run: () => {
                latest.current.onCheck()
                return true
              },
            },
            // Tab moves on to the buttons, as it does everywhere else on the page.
            ...defaultKeymap,
            ...historyKeymap,
          ]),
          history(),
          drawSelection(),
          indentOnInput(),
          bracketMatching(),
          indentUnit.of("    "),
          program,
          syntaxHighlighting(highlighter),
          marked,
          numbered ? lineNumbers() : [],
          EditorView.contentAttributes.of({ "aria-label": "Program" }),
          EditorView.updateListener.of((update) => {
            if (update.docChanged)
              latest.current.onChange(update.state.doc.toString())
          }),
        ],
      }),
    })
    view.current = editor
    return () => editor.destroy()
  }, [numbered])

  useEffect(() => {
    const editor = view.current!
    if (editor.state.doc.toString() !== value)
      editor.dispatch({
        changes: { from: 0, to: editor.state.doc.length, insert: value },
      })
  }, [value])

  useEffect(() => {
    view.current!.dispatch({ effects: markLines.of(problemLines) })
  }, [problemLines])

  return <div ref={place} className="h-full" />
}
