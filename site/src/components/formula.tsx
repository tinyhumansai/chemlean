/** A formula with its counts set as subscripts. */
export function Formula({ children }: { children: string }) {
  return (
    <span>
      {children.split(/(\d+)/).map((part, i) =>
        i % 2 ? (
          <sub key={i} className="text-[0.6em]">
            {part}
          </sub>
        ) : (
          part
        )
      )}
    </span>
  )
}
