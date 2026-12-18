export interface Core {
  stringToNewUTF8(text: string): number
  UTF8ToString(ptr: number): string
  _free(ptr: number): void
  _clear_spectra(): void
  _error_text(): number
  _warning_text(): number
  _put(id: number, ptr: number): number
  _scale(id: number, w: number): number
  _impurity(id: number, d: number, s: number, e: number): number
  _sample(id: number, op: number, x: number, y: number): number
  _imaginary(): number
  _pick(ptr: number): number
  _dump(id: number): number
}
export default function init(): Promise<Core>
