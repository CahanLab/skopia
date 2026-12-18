import { describe, it, expect } from 'vitest'
import { nameMatches, filterEntries, limitsText, folderText } from './fileSearch'

describe('nameMatches', () => {
  it('needs every word, anywhere in the name, case ignored', () => {
    expect(nameMatches('kelly_limb_E11.5.h5ad', 'limb e11')).toBe(true)
    expect(nameMatches('kelly_limb_E11.5.h5ad', 'E11 LIMB')).toBe(true)
    expect(nameMatches('kelly_heart_E11.5.h5ad', 'limb e11')).toBe(false)
  })
  it('matches everything when the query is blank', () => {
    expect(nameMatches('anything', '   ')).toBe(true)
  })
})

describe('filterEntries', () => {
  it('keeps the entries the query names, in their order', () => {
    const entries = [{ name: 'b_limb.h5ad' }, { name: 'heart.h5ad' }, { name: 'a_limb' }]
    expect(filterEntries(entries, 'limb').map((e) => e.name)).toEqual(['b_limb.h5ad', 'a_limb'])
    expect(filterEntries(entries, '')).toBe(entries)
  })
})

const LIMITS = { max_depth: 8, max_results: 200, max_dirs: 5000, time_budget: 3 }

describe('limitsText', () => {
  it('is empty when the walk finished', () => {
    expect(limitsText([], LIMITS)).toBe('')
  })
  it('says what stopped the search, most important first', () => {
    expect(limitsText(['results'], LIMITS)).toBe('Showing the first 200 matches; add a word to narrow the search.')
    expect(limitsText(['time'], LIMITS)).toBe('Stopped after 3 seconds; folders further down were not searched.')
    expect(limitsText(['folders'], LIMITS)).toBe('Stopped after 5,000 folders; folders further down were not searched.')
    expect(limitsText(['depth'], LIMITS)).toBe('Folders more than 8 levels down were not searched.')
    expect(limitsText(['depth', 'time'], LIMITS)).toBe('Stopped after 3 seconds; folders further down were not searched.')
  })
})

describe('folderText', () => {
  it('names where a hit is, relative to the folder searched', () => {
    expect(folderText('')).toBe('in this folder')
    expect(folderText('a/b')).toBe('in a/b')
  })
})
