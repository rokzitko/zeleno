import { compute, initialize } from './engine'
import type { Model, Plane, Pair, Session } from './model'
import { sampling } from './zoom'

const ready = initialize()
const cache = new Map<string, ReturnType<typeof compute>>()
self.onmessage = async ({
  data,
}: {
  data: {
    model: Model
    plane: Plane
    detail: boolean
    id: number
    snapshots: Model[]
    width?: number
    zoom?: Session['zoom']
    imagDomain?: Pair
  }
}) => {
  try {
    await ready
    const snapshots = data.snapshots.map((m) => {
      const plan = sampling(m, data.zoom)
      const key = JSON.stringify([m, plan])
      const existing = cache.get(key)
      if (existing) return existing
      const result = compute(m, 'G', data.detail, false, undefined, { samples: plan })
      if (cache.size >= 8) cache.delete(cache.keys().next().value!)
      cache.set(key, result)
      return result
    })
    const result = compute(data.model, data.plane, data.detail, true, data.width, {
      domain: data.zoom?.plane,
      imagDomain: data.imagDomain,
      samples: sampling(data.model, data.zoom),
    })
    self.postMessage({ id: data.id, result, snapshots })
  } catch (e) {
    self.postMessage({ id: data.id, error: String(e instanceof Error ? e.message : e) })
  }
}
