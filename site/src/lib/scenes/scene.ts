/** What the scenes on the front page share: a canvas that moves only while it can be seen. */

export type Vector = [number, number, number]

export type Moment = {
  pen: CanvasRenderingContext2D
  width: number
  height: number
  /** Since the last picture, and since the page was opened, in seconds. */
  passed: number
  now: number
  /** The colour of the text around the scene, which changes when a claim holds. */
  ink: string
  pointer?: [number, number]
  /** The reader asked for less motion, so draw how it ends. */
  still: boolean
}

export type Drawing<Choice> = {
  /** Called for each choice, and again when the size of the canvas has changed. */
  set(choice: Choice, width: number, height: number, still: boolean): void
  draw(moment: Moment): void
}

export type Scene<Choice> = { set(choice: Choice): void; close(): void }

export function openScene<Choice>(
  canvas: HTMLCanvasElement,
  drawing: Drawing<Choice>
): Scene<Choice> {
  const pen = canvas.getContext("2d")!
  const still = matchMedia("(prefers-reduced-motion: reduce)").matches
  let chosen: { choice: Choice } | undefined
  let width = 0
  let height = 0
  let frame = 0
  let before = 0
  let visible = false
  let pointer: [number, number] | undefined

  function tick(time: number) {
    const passed = Math.min(0.05, (time - before) / 1000)
    before = time
    pen.clearRect(0, 0, width, height)
    const ink = getComputedStyle(canvas).color
    const now = time / 1000
    drawing.draw({ pen, width, height, passed, now, ink, pointer, still })
    frame = visible && !still ? requestAnimationFrame(tick) : 0
  }

  function wake() {
    if (frame || !visible || !width || !chosen) return
    before = performance.now()
    frame = requestAnimationFrame(tick)
  }

  const resized = new ResizeObserver(([entry]) => {
    const scale = Math.min(devicePixelRatio, 2)
    ;({ width, height } = entry.contentRect)
    canvas.width = width * scale
    canvas.height = height * scale
    pen.setTransform(scale, 0, 0, scale, 0, 0)
    if (chosen && width) drawing.set(chosen.choice, width, height, still)
    wake()
  })
  resized.observe(canvas)
  const seen = new IntersectionObserver(([entry]) => {
    visible = entry.isIntersecting
    wake()
  })
  seen.observe(canvas)

  function follow(event: PointerEvent) {
    const box = canvas.getBoundingClientRect()
    pointer = [event.clientX - box.left, event.clientY - box.top]
  }
  function forget() {
    pointer = undefined
  }
  canvas.addEventListener("pointermove", follow)
  canvas.addEventListener("pointerleave", forget)

  return {
    set(choice) {
      chosen = { choice }
      if (width) drawing.set(choice, width, height, still)
      wake()
    },
    close() {
      cancelAnimationFrame(frame)
      resized.disconnect()
      seen.disconnect()
      canvas.removeEventListener("pointermove", follow)
      canvas.removeEventListener("pointerleave", forget)
    },
  }
}

export function rotate([x, y, z]: Vector, [a, b, c]: Vector): Vector {
  const y1 = y * Math.cos(a) - z * Math.sin(a)
  const z1 = y * Math.sin(a) + z * Math.cos(a)
  const x2 = x * Math.cos(b) + z1 * Math.sin(b)
  const z2 = z1 * Math.cos(b) - x * Math.sin(b)
  return [
    x2 * Math.cos(c) - y1 * Math.sin(c),
    x2 * Math.sin(c) + y1 * Math.cos(c),
    z2,
  ]
}

/** A ball lit from the upper left, drawn once and then stamped wherever it is needed. */
export function ball([light, body, shade]: [
  string,
  string,
  string,
]): HTMLCanvasElement {
  const side = 512
  const canvas = document.createElement("canvas")
  canvas.width = canvas.height = side
  const pen = canvas.getContext("2d")!
  const r = side / 2
  const fill = pen.createRadialGradient(
    r * 0.68,
    r * 0.58,
    r * 0.05,
    r * 0.9,
    r * 0.85,
    r * 1.18
  )
  fill.addColorStop(0, light)
  fill.addColorStop(0.38, body)
  fill.addColorStop(1, shade)
  pen.beginPath()
  pen.arc(r, r, r - 1, 0, Math.PI * 2)
  pen.fillStyle = fill
  pen.fill()
  // Light that comes back from the solution, along the lower edge.
  pen.clip()
  // The inner circle has to lie within the outer one, or the light covers the whole ball.
  const rim = pen.createRadialGradient(
    r * 0.9,
    r * 0.88,
    r * 0.84,
    r,
    r,
    r * 1.03
  )
  rim.addColorStop(0, "rgba(224,140,245,0)")
  rim.addColorStop(1, "rgba(224,140,245,0.5)")
  pen.fillStyle = rim
  pen.fillRect(0, 0, side, side)
  return canvas
}

export function stamp(
  pen: CanvasRenderingContext2D,
  picture: HTMLCanvasElement,
  x: number,
  y: number,
  radius: number
) {
  pen.drawImage(picture, x - radius, y - radius, radius * 2, radius * 2)
}
