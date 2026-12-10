/**
 * The scene on the front page: molecules that drift about, and outlines of those to be made.
 *
 * Every atom sits in a seat of some molecule. Once the reaction balances, the molecules on the
 * right have exactly one seat for each atom on the left, so all of them can move over.
 */

import { type Element, PRODUCTS, REACTANTS } from "@/lib/balance"

type Vector = [number, number, number]
type Shape = { element: Element; at: Vector }[]

const SIZE: Record<Element, number> = { C: 1, H: 0.66, O: 0.94 }

// The usual colours for atoms, as light, body, and shade.
const PAINT: Record<Element, [string, string, string]> = {
  C: ["#a79db0", "#3b3542", "#120d16"],
  H: ["#ffffff", "#eee6f3", "#a58db3"],
  O: ["#ffb3ab", "#e5484d", "#7d1230"],
}

const corner = 1.16 / Math.sqrt(3)
const bend = ((104.5 / 2) * Math.PI) / 180

/** Where the atoms of each molecule are, around its middle. */
const SHAPES: Record<string, Shape> = {
  CH4: [
    { element: "C", at: [0, 0, 0] },
    { element: "H", at: [corner, corner, corner] },
    { element: "H", at: [-corner, -corner, corner] },
    { element: "H", at: [-corner, corner, -corner] },
    { element: "H", at: [corner, -corner, -corner] },
  ],
  O2: [
    { element: "O", at: [-0.64, 0, 0] },
    { element: "O", at: [0.64, 0, 0] },
  ],
  CO2: [
    { element: "C", at: [0, 0, 0] },
    { element: "O", at: [-1.25, 0, 0] },
    { element: "O", at: [1.25, 0, 0] },
  ],
  H2O: [
    { element: "O", at: [0, -0.2, 0] },
    {
      element: "H",
      at: [1.05 * Math.sin(bend), 1.05 * Math.cos(bend) - 0.2, 0],
    },
    {
      element: "H",
      at: [-1.05 * Math.sin(bend), 1.05 * Math.cos(bend) - 0.2, 0],
    },
  ],
}

type Molecule = {
  key: string
  shape: Shape
  /** Where it belongs, where it is, and how large it is drawn. */
  home: [number, number]
  place: [number, number]
  size: number
  full: number
  turn: Vector
  spin: Vector
  leaving: boolean
}

type Seat = { molecule: Molecule; index: number }
type Atom = {
  element: Element
  seat: Seat
  /** Where a move began, and how far along it is. */
  from?: { at: Vector; size: number; bow: number; wait: number }
  time: number
}

const MOVE = 1.5

/** The same wobble every time, so that a molecule keeps its place when others come and go. */
function scatter(key: string, salt: number): number {
  let hash = salt * 2654435761
  for (const letter of key) hash = Math.imul(hash ^ letter.charCodeAt(0), 16777619)
  return ((hash >>> 0) % 1000) / 500 - 1
}

function rotate([x, y, z]: Vector, [a, b, c]: Vector): Vector {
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

/** A lit ball, drawn once and then stamped wherever it is needed. */
function ball(element: Element): HTMLCanvasElement {
  const side = 256
  const canvas = document.createElement("canvas")
  canvas.width = canvas.height = side
  const pen = canvas.getContext("2d")!
  const r = side / 2 - 1
  const [light, body, shade] = PAINT[element]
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
  pen.arc(side / 2, side / 2, r, 0, Math.PI * 2)
  pen.fillStyle = fill
  pen.fill()
  // Light that comes back from the solution, along the lower edge.
  pen.clip()
  const rim = pen.createRadialGradient(
    r * 0.82,
    r * 0.78,
    r * 0.95,
    r,
    r,
    r * 1.08
  )
  rim.addColorStop(0, "rgba(224,140,245,0)")
  rim.addColorStop(1, "rgba(224,140,245,0.55)")
  pen.fillStyle = rim
  pen.fillRect(0, 0, side, side)
  return canvas
}

export type Stage = {
  set(coefficients: number[], balanced: boolean): void
  close(): void
}

export function openStage(canvas: HTMLCanvasElement): Stage {
  const pen = canvas.getContext("2d")!
  const still = matchMedia("(prefers-reduced-motion: reduce)").matches
  const balls = { C: ball("C"), H: ball("H"), O: ball("O") }
  let molecules: Molecule[] = []
  let atoms: Atom[] = []
  let wanted: [number[], boolean] | undefined
  let width = 0
  let height = 0
  let frame = 0
  let before = 0
  let visible = false
  let pointer: [number, number] | undefined
  let flash = 0

  /** Share out one half of the stage among the molecules on that side. */
  function arrange(side: Molecule[], left: number) {
    const half = width / 2
    const columns = Math.max(
      1,
      Math.round(Math.sqrt((side.length * half) / height))
    )
    const rows = Math.ceil(side.length / columns)
    const cell = Math.min(half / columns, height / rows)
    side.forEach((molecule, i) => {
      const row = Math.floor(i / columns)
      const inRow = Math.min(columns, side.length - row * columns)
      const shift = (i % columns) - (inRow - 1) / 2
      molecule.full = Math.min(cell / 4.3, 62)
      molecule.home = [
        left +
          half / 2 +
          shift * (half / columns) +
          scatter(molecule.key, 1) * cell * 0.1,
        height / 2 +
          (row - (rows - 1) / 2) * (height / rows) +
          scatter(molecule.key, 2) * cell * 0.1,
      ]
      if (!molecule.size) molecule.place = [...molecule.home]
    })
  }

  function seats(side: Molecule[]): Seat[] {
    return side.flatMap((molecule) =>
      molecule.shape.map((_, index) => ({ molecule, index }))
    )
  }

  const elementOf = ({ molecule, index }: Seat) => molecule.shape[index].element

  function positionOf({ molecule, index }: Seat): {
    at: Vector
    size: number
  } {
    const { element, at } = molecule.shape[index]
    const [x, y, z] = rotate(at, molecule.turn)
    const near = 1 + z * 0.07
    return {
      at: [
        molecule.place[0] + x * molecule.size * near,
        molecule.place[1] + y * molecule.size * near,
        z * molecule.size,
      ],
      size: SIZE[element] * molecule.size * near,
    }
  }

  function apply(coefficients: number[], balanced: boolean) {
    const old = new Map(molecules.map((molecule) => [molecule.key, molecule]))
    const sides = [REACTANTS, PRODUCTS].map((terms, s) =>
      terms.flatMap(({ formula }, t) =>
        Array.from(
          { length: coefficients[s * REACTANTS.length + t] },
          (_, i): Molecule => {
            const key = `${formula} ${i}`
            const known = old.get(key)
            if (known) {
              known.leaving = false
              return known
            }
            return {
              key,
              shape: SHAPES[formula],
              home: [0, 0],
              place: [0, 0],
              size: 0,
              full: 0,
              turn: [3, 4, 5].map((n) => scatter(key, n) * 3) as Vector,
              spin: [6, 7, 8].map((n) => scatter(key, n) * 0.35) as Vector,
              leaving: false,
            }
          }
        )
      )
    )
    arrange(sides[0], 0)
    arrange(sides[1], width / 2)
    const staying = sides.flat()
    const leaving = molecules.filter((m) => !staying.includes(m))
    for (const molecule of leaving) {
      molecule.full = 0
      molecule.leaving = true
    }
    molecules = [...staying, ...leaving]

    // Give every atom a seat on the side where atoms belong now, nearest its old one if it can.
    const open = seats(balanced ? sides[1] : sides[0])
    const taken = (seat: Seat) =>
      open.findIndex(
        (free) => free.molecule === seat.molecule && free.index === seat.index
      )
    const moving = atoms.filter((atom) => {
      const at = taken(atom.seat)
      if (at >= 0) open.splice(at, 1)
      return at < 0
    })
    const gone = new Set<Atom>()
    for (const atom of moving) {
      const at = open.findIndex((seat) => elementOf(seat) === atom.element)
      // An atom of a molecule that was taken away shrinks along with it.
      if (at < 0 || atom.seat.molecule.leaving) {
        if (!atom.seat.molecule.leaving) gone.add(atom)
        continue
      }
      if (!still)
        atom.from = {
          ...drawn(atom),
          bow: (Math.random() - 0.5) * height * 0.9,
          wait: Math.random() * 0.35,
        }
      atom.time = 0
      atom.seat = open.splice(at, 1)[0]
    }
    atoms = [
      ...atoms.filter((atom) => !gone.has(atom)),
      ...open.map((seat) => ({ element: elementOf(seat), seat, time: 0 })),
    ]
    if (balanced && moving.length) flash = 1
  }

  /** Where an atom is now, which while it moves is on a bowed path between two seats. */
  function drawn(atom: Atom): { at: Vector; size: number } {
    const goal = positionOf(atom.seat)
    if (!atom.from) return goal
    const { at, size, bow, wait } = atom.from
    const share = Math.max(0, Math.min(1, (atom.time - wait) / (MOVE - 0.35)))
    const s = share ** 2 * (3 - 2 * share)
    const mix = (a: number, b: number) => a + (b - a) * s
    return {
      at: [
        mix(at[0], goal.at[0]),
        mix(at[1], goal.at[1]) + Math.sin(s * Math.PI) * bow,
        mix(at[2], goal.at[2]),
      ],
      size: mix(size, goal.size),
    }
  }

  function step(seconds: number, now: number) {
    const ease = still ? 1 : 1 - Math.exp(-seconds * 5)
    for (const molecule of molecules) {
      const bob = still ? 0 : molecule.full * 0.16
      let x =
        molecule.home[0] + Math.sin(now * 0.5 + molecule.spin[0] * 20) * bob
      let y =
        molecule.home[1] + Math.cos(now * 0.6 + molecule.spin[1] * 20) * bob
      if (pointer && !still) {
        // Molecules give way to the pointer.
        const dx = x - pointer[0]
        const dy = y - pointer[1]
        const far = Math.hypot(dx, dy) || 1
        const push = 46 * Math.exp(-((far / 130) ** 2))
        x += (dx / far) * push
        y += (dy / far) * push
      }
      molecule.place[0] += (x - molecule.place[0]) * ease
      molecule.place[1] += (y - molecule.place[1]) * ease
      molecule.size += (molecule.full - molecule.size) * ease
      if (!still)
        molecule.turn = molecule.turn.map(
          (angle, i) => angle + molecule.spin[i] * seconds
        ) as Vector
    }
    molecules = molecules.filter((m) => !m.leaving || m.size > 0.5)
    atoms = atoms.filter((atom) => molecules.includes(atom.seat.molecule))
    for (const atom of atoms) {
      atom.time += seconds
      if (atom.from && atom.time > MOVE) atom.from = undefined
    }
    flash = Math.max(0, flash - seconds / 1.3)
  }

  /** The joint outline of a molecule that has no atoms yet. */
  function outline(molecule: Molecule, ink: string) {
    const circles = molecule.shape.map((_, index) =>
      positionOf({ molecule, index })
    )
    const trace = (grow: number) => {
      for (const { at, size } of circles) {
        pen.beginPath()
        pen.arc(at[0], at[1], Math.max(0, size + grow), 0, Math.PI * 2)
        pen.fill()
      }
    }
    pen.fillStyle = ink
    trace(0)
    pen.globalCompositeOperation = "destination-out"
    pen.fillStyle = "#000"
    trace(-1.5)
    pen.globalCompositeOperation = "source-over"
    pen.globalAlpha = 0.07
    pen.fillStyle = ink
    trace(-1.5)
    pen.globalAlpha = 1
  }

  function draw() {
    pen.clearRect(0, 0, width, height)
    const ink = getComputedStyle(canvas).color
    const full = new Set(atoms.map((atom) => atom.seat.molecule))
    for (const molecule of molecules)
      if (!full.has(molecule) || atoms.some((a) => a.from))
        outline(molecule, ink)

    if (flash > 0) {
      const size = width * (0.25 + 0.5 * (1 - flash))
      const fire = pen.createRadialGradient(
        width / 2,
        height / 2,
        0,
        width / 2,
        height / 2,
        size
      )
      fire.addColorStop(0, `rgba(255, 214, 150, ${0.75 * flash})`)
      fire.addColorStop(0.35, `rgba(255, 140, 110, ${0.4 * flash})`)
      fire.addColorStop(1, "rgba(224, 140, 245, 0)")
      pen.fillStyle = fire
      pen.fillRect(0, 0, width, height)
    }

    atoms
      .map((atom) => ({ element: atom.element, ...drawn(atom) }))
      .sort((a, b) => a.at[2] - b.at[2])
      .forEach(({ element, at, size }) => {
        if (size > 0.5)
          pen.drawImage(
            balls[element],
            at[0] - size,
            at[1] - size,
            size * 2,
            size * 2
          )
      })
  }

  function tick(time: number) {
    const seconds = Math.min(0.05, (time - before) / 1000)
    before = time
    step(seconds, time / 1000)
    draw()
    frame = visible && !still ? requestAnimationFrame(tick) : 0
  }

  function wake() {
    if (frame || !visible || !width) return
    before = performance.now()
    frame = requestAnimationFrame(tick)
  }

  const resized = new ResizeObserver(([entry]) => {
    const scale = Math.min(devicePixelRatio, 2)
    ;({ width, height } = entry.contentRect)
    canvas.width = width * scale
    canvas.height = height * scale
    pen.setTransform(scale, 0, 0, scale, 0, 0)
    if (wanted && width) apply(...wanted)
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
    set(coefficients, balanced) {
      wanted = [coefficients, balanced]
      if (width) apply(coefficients, balanced)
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
