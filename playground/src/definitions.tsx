import { useId, useLayoutEffect, useRef, useState, type ReactNode } from 'react'
import { createPortal } from 'react-dom'
import { fmt, type Chart } from './model'
import type { Plots } from './plots'

type Info = [equation: ReactNode, explanation: string]

// Put the definition outside the scrollable editor and clipped plot cards.
export function Term({ info, children }: { info?: Info; children: ReactNode }) {
  const id = useId()
  const anchor = useRef<HTMLSpanElement>(null)
  const tip = useRef<HTMLSpanElement>(null)
  const [open, show] = useState(false)
  useLayoutEffect(() => {
    if (!open || !tip.current || !anchor.current) return
    const box = anchor.current.getBoundingClientRect()
    const { width, height } = tip.current.getBoundingClientRect()
    const left = Math.max(10, Math.min(box.left, innerWidth - width - 10))
    const top = box.bottom + height + 12 < innerHeight ? box.bottom + 8 : box.top - height - 8
    tip.current.style.left = `${left}px`
    tip.current.style.top = `${Math.max(8, top)}px`
    const dismiss = () => show(false)
    const key = (e: KeyboardEvent) => {
      if (e.key === 'Escape') dismiss()
    }
    window.addEventListener('keydown', key)
    window.addEventListener('scroll', dismiss, true)
    window.addEventListener('resize', dismiss)
    return () => {
      window.removeEventListener('keydown', key)
      window.removeEventListener('scroll', dismiss, true)
      window.removeEventListener('resize', dismiss)
    }
  }, [open])
  if (!info) return <>{children}</>
  return (
    <span
      ref={anchor}
      className="term"
      tabIndex={0}
      aria-describedby={open ? id : undefined}
      onPointerEnter={() => show(true)}
      onPointerLeave={() => show(false)}
      onFocus={() => show(true)}
      onBlur={() => show(false)}
    >
      {children}
      {open &&
        anchor.current &&
        createPortal(
          <span ref={tip} id={id} role="tooltip" className="definition">
            <span className="equation">{info[0]}</span>
            {info[1]}
          </span>,
          anchor.current.closest('.app')!,
        )}
    </span>
  )
}

export function momentInfo(k: number): Info {
  const meaning = ['Total spectral weight', 'First energy moment', 'Second energy moment'][k]
  return [
    <>
      M<sub>{k}</sub> = ∫ {k === 1 ? 'E ' : k === 2 ? 'E² ' : ''}dρ(E)
    </>,
    `${meaning}, including all poles and continua. No Fermi factor enters. For a fixed spectrum this moment is independent of temperature and broadening.`,
  ]
}

export function occupationInfo(beta: number, input = false): Info {
  return [
    <>
      {input ? '∫ f(E) dρ(E)' : 'n = −G(β⁻)'} = ∫ dρ(E) / (e<sup>βE</sup> + 1)
    </>,
    `${input ? 'Fermi-weighted input spectral weight' : 'Finite-temperature occupation per spin'} at β = ${fmt(beta, 6)} (T = 1/β = ${fmt(1 / beta, 5)}). Energies are relative to the chemical potential.`,
  ]
}

function kernelInfo(p: Plots): Info {
  const { kind, point } = p.kernel ?? { kind: 'iw', point: Math.PI / p.m.beta }
  if (kind === 'tau')
    return [
      <>
        K(E) = e<sup>−τE</sup> / (1 + e<sup>−βE</sup>)
      </>,
      `−G(τ) = ∫ K(E) dρ(E) at τ = ${fmt(point, 5)}, β = ${fmt(p.m.beta)}. The kernel weights each energy in the imaginary-time transform.`,
    ]
  if (kind === 'real')
    return [
      p.m.eta === 0 ? 'K(E) = PV 1 / (ω − E)' : 'K(E) = (ω − E) / [(ω − E)² + η²]',
      `Re G(ω + iη) = ∫ K(E) dρ(E) at ω = ${fmt(point, 5)}. ${p.m.eta === 0 ? 'PV denotes the Cauchy principal value.' : 'Contributions on opposite sides of ω have opposite signs.'}`,
    ]
  return [
    <>
      K(E) = ω<sub>n</sub> / (ω<sub>n</sub>² + E²)
    </>,
    `−Im G(iωₙ) = ∫ K(E) dρ(E) at ωₙ = ${fmt(point, 5)}. Lower Matsubara frequencies give more weight to energies near zero.`,
  ]
}

export function chartDefinition(chart: Chart, p: Plots): Info {
  const window = p.v.text.raw
    ? ''
    : ` Estimated over the ${chart === 'time' ? 'model’s energy range' : 'sampled frequency window'}; narrow or discrete features may be missed.`
  switch (chart) {
    case 'density':
      return [
        'Aη(ω) = −Im G(ω + iη) / π',
        p.m.eta === 0
          ? 'The curve is the unbroadened continuum. Stems show discrete residues, on a separate relative scale when a continuum is present.'
          : 'Lorentzian broadening gives each pole half-width η. Stems show integrated pole weights on a separate scale.',
      ]
    case 'real':
      return [
        'Gᴿ(ω) = lim η→0⁺ G(ω + iη)',
        'G(z) = ∫ dρ(E) / (z − E). The plot evaluates the upper half-plane at the selected η. At zero, the real part is a principal value.',
      ]
    case 'iw':
      return [
        <>
          G(iω<sub>n</sub>) = ∫ dρ(E) / (iω<sub>n</sub> − E)
        </>,
        'Positive fermionic Matsubara frequencies: ωₙ = (2n + 1)π/β, n = 0, 1, … . The negative frequencies give complex conjugates.',
      ]
    case 'tau':
      return [
        <>
          G(τ) = −∫ e<sup>−τE</sup> dρ(E) / (1 + e<sup>−βE</sup>)
        </>,
        'At T = 1/β, the endpoints at 0⁺ and β⁻ are n − M₀ and −n. Zoom out to see the fermionic continuation G(τ + β) = −G(τ).',
      ]
    case 'time':
      return [
        <>
          Gᴿ(t) = −i ∫ e<sup>−itE</sup> dρ(E), t ≥ 0
        </>,
        'Retarded response in real time, with ℏ = 1. Its right limit at t = 0 is −iM₀.' + window,
      ]
    case 'plane':
      return [
        `F(z) = |F(z)| exp(i arg F(z))`,
        `Color shows the phase of ${p.plane}, brightness its magnitude. Contours mark powers of two. The dashed line is Im z = η; dots are Matsubara frequencies.`,
      ]
    case 'kernel':
      return kernelInfo(p)
    case 'cumulative':
      return [
        <>
          N(E) = ∫<sub>ε &lt; E</sub> dρ(ε)
        </>,
        'Spectral weight below E. Each pole makes a jump equal to its residue.' + window,
      ]
    case 'resolution':
      return [
        <>
          A<sub>h</sub> = −Im G(E + ih) / π
        </>,
        'Height at the probe energy E versus resolution h. When available, W(h) is the integrated weight on [E − h, E + h). Both axes use base-10 logarithms.',
      ]
    case 'tail':
      return [
        <>
          z<sup>K+1</sup> [G(z) − ∑<sub>j &lt; K</sub> M<sub>j</sub> / z<sup>j+1</sup>]
        </>,
        'After subtracting K leading moments, this scaled remainder approaches the next moment at large imaginary frequency.',
      ]
    case 'sigma':
      return [
        <>
          Σ(z) = Σ∞ + ∫ dρ<sub>Σ</sub>(E) / (z − E)
        </>,
        'Self-energy: the real static shift plus a frequency-dependent interaction correction to the inverse propagator.',
      ]
    case 'delta':
      return [
        <>
          Δ(z) = z + μ − ε<sub>d</sub> − Σ(z) − 1/G(z)
        </>,
        'Hybridization describes coupling to the bath. In the lattice update the local energy is the mean of the lattice DOS.',
      ]
    case 'weiss':
      return [
        'G₀(z) = 1 / [1/G(z) + Σ(z)]',
        'The impurity propagator in the same bath with the self-energy removed.',
      ]
    case 'dos':
      return [
        'G(z) = ∫ dρ₀(E) / [z + μ − Σ(z) − E]',
        'Noninteracting lattice density of states. The lattice integral uses unit total weight.',
      ]
  }
}

export const parameterInfo: Record<string, Info> = {
  'Inverse temp.': [
    'β = 1 / T',
    'In units with the Boltzmann constant set to one. Changing β changes thermal weights and Matsubara sampling while keeping the input spectrum fixed.',
  ],
  Broadening: [
    'z = ω + iη',
    'Lorentzian half-width for real-frequency curves. Move the slider fully left or enter 0 for the retarded boundary η → 0⁺.',
  ],
  'Energy range': [
    '−R ≤ ω ≤ R',
    'Half-width of the initial frequency window. It also sets the starting ranges for real time and the complex plane.',
  ],
  Frequencies: [
    'ωₙ = (2n + 1)π / β',
    'Initial count of positive fermionic frequencies, starting with n = 0. Zooming out adds samples for plotting only.',
  ],
  'Chemical potential': [
    'q(z) = z + μ − Σ(z)',
    'The chemical potential shifts the energy reference in Dyson’s equation.',
  ],
  'Static term': [
    'Σ∞ = lim |z|→∞ Σ(z)',
    'Frequency-independent real part of the self-energy. The dynamic components are added separately.',
  ],
  Level: [
    <>
      G⁻¹ = z + μ − ε<sub>d</sub> − Δ − Σ
    </>,
    'Bare impurity level before the bath and interaction corrections.',
  ],
  'Interaction share': [
    'Σ = λ/z, Δ = (1 − λ)/z',
    'Fraction of the pole assigned to the self-energy. The total dynamic term stays fixed.',
  ],
  Interaction: [
    'U · interaction energy',
    'In the centered Hubbard atom the poles lie at ±U/2. For the half-filled Falicov–Kimball solver, the target self-energy weight is U²/4.',
  ],
  'Moment test': [
    '∫ dρΣ = U²/4',
    'Expected dynamic self-energy weight for the half-filled symmetric Hubbard model.',
  ],
  Mixing: [
    <>
      Σ′ = (1 − α)Σ + αΣ<sub>target</sub>
    </>,
    'Fraction α of the new Falicov–Kimball update used at each step.',
  ],
  Energy: [
    <>
      F<sub>pole</sub>(z) = W / (z − E)
    </>,
    'Position E of this discrete spectral line.',
  ],
  Weight: [
    <>
      W = ∫ dρ<sub>component</sub>
    </>,
    'Integrated residue of a pole or total weight of a normalized continuum. A reflected pair splits this weight equally.',
  ],
  Scale: [
    'ρ(E) → s ρ(E)',
    'Multiplier of the tabulated prefactor. The same scale applies to a reflected copy.',
  ],
  Shift: ['ρ(E) → ρ(E − δ)', 'Translate all knot energies and the band window by δ.'],
  Center: ['E = E₀', 'Center of the unreflected band or peak.'],
  'Half-width': [
    <>
      D = (E<sub>max</sub> − E<sub>min</sub>) / 2
    </>,
    'Half the span from the lower to the upper outer band edge.',
  ],
  'Std. dev.': [
    'D² = ∫ (E − ⟨E⟩)² dρ₀(E)',
    'Standard deviation of the normalized lattice density of states.',
  ],
  σ: [
    <>
      ρ(E) ∝ e<sup>−(E − E₀)²/(2σ²)</sup>
    </>,
    'Gaussian standard deviation before truncation.',
  ],
  HWHM: ['ρ(E) ∝ 1 / [(E − E₀)² + γ²]', 'Lorentzian half-width at half maximum γ.'],
  Gap: ['|E − E₀| < Δ', 'No continuum weight lies within the superconducting gap.'],
  'Power r': ['ρ(E) ∝ |E − E₀|ʳ', 'Power at the pseudogap center.'],
  'Power L': [
    <>
      (E − a)<sup>p</sup>
    </>,
    'Power factor at the lower edge a.',
  ],
  'Power R': [
    <>
      (b − E)<sup>q</sup>
    </>,
    'Power factor at the upper edge b.',
  ],
  'Log L': [
    <>
      log<sup>l</sup>[(b − a)/(E − a)]
    </>,
    'Logarithmic factor at the lower edge a.',
  ],
  'Log R': [
    <>
      log<sup>r</sup>[(b − a)/(b − E)]
    </>,
    'Logarithmic factor at the upper edge b.',
  ],
}
