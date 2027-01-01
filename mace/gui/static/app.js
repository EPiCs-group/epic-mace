'use strict'

/* ---------- state ---------- */

const $ = id => document.getElementById(id)
const Letters = 'ABCD'
const Colors = ['#257de0', '#f47230', '#00b894', '#b0267a']
const KJ = 4.184
// colours and radii (A) of the ball-and-stick pictures
const Elements = {
  H: ['#ededed', 0.17], C: ['#61666f', 0.25], N: ['#3359d9', 0.27], O: ['#db2e29', 0.27], F: ['#3bb3a9', 0.26],
  Si: ['#c9a66b', 0.34], P: ['#f28c1a', 0.34], S: ['#ebcc26', 0.34], Cl: ['#33b340', 0.34], Br: ['#9a4a2a', 0.36],
  I: ['#7b4bb0', 0.38], B: ['#e8a598', 0.27], Se: ['#d08a1e', 0.35]
}
const MetalColor = '#8c95a3'
const CameraZ = 150 // of 3Dmol, with a field of view of 20 degrees

const state = {
  overview: null, system: null, level: null, slots: [null, null, null, null], ref: null, frame: null, hidden: new Set(),
  atoms: {}, clean: false, side: false, comparison: null, allAngles: false, view: null
}
let viewer = null
const grids = {}
let request = 0

async function get(path, params) {
  const res = await fetch(path + (params ? '?' + new URLSearchParams(params) : ''))
  const data = await res.json()
  if (!res.ok) throw new Error(data.error || res.statusText)
  return data
}

function el(tag, attrs, ...children) {
  const node = document.createElement(tag)
  for (const [key, val] of Object.entries(attrs || {})) {
    if (key.startsWith('on')) node.addEventListener(key.slice(2), val)
    else if (key.startsWith('aria-')) node.setAttribute(key, val)
    else if (val === true) node.setAttribute(key, '')
    else if (val !== false && val != null) node.setAttribute(key, val)
  }
  node.append(...children.filter(child => child != null))
  return node
}

function svg(tag, attrs, text) {
  const node = document.createElementNS('http://www.w3.org/2000/svg', tag)
  for (const [key, val] of Object.entries(attrs || {})) node.setAttribute(key, val)
  if (text != null) node.textContent = text
  return node
}

function say(text) {
  $('message').textContent = text || ''
  $('message').hidden = !text
}

/* ---------- texts ---------- */

const energyFactor = () => $('unit').value === 'kJ/mol' ? KJ : 1
const number = (val, digits) => {
  const text = val.toFixed(digits)
  return Number(text) === 0 ? (0).toFixed(digits) : text.replace('-', '\u2212')
}
const signed = (val, digits) => (Number(val.toFixed(digits)) > 0 ? '+' : '') + number(val, digits)
const energy = val => number(val*energyFactor(), 1)
const subscripts = text => text.replace(/\d/g, digit => '₀₁₂₃₄₅₆₇₈₉'[digit])
const charge = q => q === 0 ? '0' : (q > 0 ? '+' : '\u2212') + Math.abs(q)

function symbols(item) {
  const skew = { Delta: 'Δ', Lambda: 'Λ' }[item.skew_line] || item.skew_line
  return [item.iupac || item.geom, skew, item.ligand_stereo].filter(Boolean).join(' ')
}

// with the direction of groups that the IUPAC descriptor does not tell
const descriptor = item => symbols(item) + (item.orientation ? `, ${item.orientation}` : '')

/* ---------- entries of the energy diagram ---------- */

const level = () => state.system.levels.find(item => item.key === state.level)
const slotOf = id => state.slots.indexOf(id)
const picked = () => state.slots.filter(id => id != null)

function isomersInOrder() {
  const lowest = {}
  for (const item of level() ? level().entries : []) {
    if (!lowest[item.iso] || item.dE < lowest[item.iso].dE) lowest[item.iso] = item
  }
  const isomers = state.system.isomers.map(isomer => ({ ...isomer, lowest: lowest[isomer.iso] }))
  if ($('order').value === 'energy') {
    isomers.sort((a, b) => (a.lowest ? a.lowest.dE : Infinity) - (b.lowest ? b.lowest.dE : Infinity) || a.iso - b.iso)
  }
  return isomers
}

function toggle(id) {
  const slot = slotOf(id)
  if (slot >= 0) state.slots[slot] = null
  else if (!state.slots.includes(null)) {
    return say('Four structures can be compared at once. Remove one of them first.')
  } else state.slots[state.slots.indexOf(null)] = id
  say('')
  state.hidden.delete(id)
  if (!picked().includes(state.ref)) state.ref = picked()[0] ?? null
  refresh()
}

function drawDiagram() {
  const box = $('diagram')
  const isomers = isomersInOrder()
  const entries = level() ? level().entries : []
  const left = 46, top = 14, height = Math.max(110, Math.min(190, window.innerHeight*0.17)), bottom = 8
  const avail = box.clientWidth - 24 - left
  const column = Math.max(96, Math.min(190, avail/isomers.length))
  const width = left + column*isomers.length
  const factor = energyFactor()
  const max = Math.max(1, ...entries.map(item => item.dE*factor))
  const step = [0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000].find(s => max/s <= 4.5) || max/4
  const y = val => top + height - val*factor/(max*1.04)*height
  const plot = svg('svg', { class: 'plot', width, height: top + height + bottom, role: 'group',
    'aria-label': 'Relative energies of the structures' })
  for (let val = 0; val <= max*1.04; val += step) {
    const pos = y(val/factor)
    plot.append(svg('line', { class: val ? 'grid' : 'zero', x1: left, x2: width, y1: pos, y2: pos }))
    plot.append(svg('text', { x: left - 8, y: pos + 4, 'text-anchor': 'end' }, String(Math.round(val*100)/100)))
  }
  const row = el('div', { class: 'isomers', style: `padding-left: ${left}px` })
  isomers.forEach((isomer, k) => {
    const middle = left + column*(k + 0.5)
    // points that would overlap are moved sideways
    const placed = []
    const own = entries.filter(item => item.iso === isomer.iso)
      .sort((a, b) => (slotOf(b.id) >= 0) - (slotOf(a.id) >= 0) || a.dE - b.dE)
    for (const item of own) {
      const r = slotOf(item.id) >= 0 ? 9 : 5
      const pos = y(item.dE)
      let shift = 0
      for (let n = 1; n < 60; n++) {
        if (Math.abs(shift) + r > column/2) { shift = 0; break }
        if (placed.every(p => Math.hypot(p.x - shift, p.y - pos) >= p.r + r + 1)) break
        shift = (n % 2 ? 1 : -1)*Math.ceil(n/2)*3
      }
      placed.push({ x: shift, y: pos, r })
      plot.append(mark(item, isomer, middle + shift, pos, r))
    }
    const low = isomer.lowest
    const button = el('button', { class: 'isomer', style: `width: ${column}px`, disabled: !low,
      title: low ? `Pick the lowest structure of this stereomer (${isomer.family_code || isomer.geom})` : null, onclick: () => toggle(low.id) })
    if (isomer.svg) button.insertAdjacentHTML('beforeend', isomer.svg)
    else button.append(el('span', { class: 'nosvg' }, 'no 3D'))
    button.append(el('b', {}, symbols(isomer)))
    if (isomer.orientation) button.append(el('span', { class: 'orientation' }, isomer.orientation))
    button.append(`isomer ${isomer.iso}`)
    if (low) button.append(` · ${energy(low.dE)}`)
    else if (isomer.failure) button.title = isomer.failure
    row.append(button)
  })
  box.replaceChildren(plot, row)
}

function mark(item, isomer, x, y, r) {
  const slot = slotOf(item.id)
  const name = `isomer ${item.iso}, conformer ${item.conf}, ${energy(item.dE)} ${$('unit').value}`
  const group = svg('g', { class: 'mark' + (slot >= 0 ? ' picked' : '') + (item.flags.length ? ' flagged' : '') + (item.left_out ? ' left-out' : ''),
    tabindex: 0, role: 'button', 'aria-pressed': slot >= 0, 'aria-label': [name, ...item.flags].join(', '),
    transform: `translate(${x} ${y})` })
  // the target is larger than the point
  group.append(svg('circle', { r: r + 3, fill: 'transparent' }))
  group.append(svg('circle', { r, class: 'dot' + (slot >= 0 ? ` s${slot}` : '') }))
  if (slot >= 0) group.append(svg('text', { y: 4, class: slot === 1 || slot === 2 ? 'dark' : '' }, Letters[slot]))
  if (item.flags.length) group.append(svg('path', { d: `M${r - 1} ${-r - 7} l4.5 8 h-9 z`, fill: '#9a3b0c' }))
  const lines = [`${descriptor(isomer)} · isomer ${item.iso} · conformer ${item.conf}`,
    `${energy(item.dE)} ${$('unit').value} above the lowest structure`]
  if (item.source === 'crest') lines.push('found by CREST')
  if (item.shape) lines.push(`shape ${item.shape}`)
  if (item.rmsd != null && item.source !== 'crest') lines.push(`moved by ${number(item.rmsd, 2)} Å (RMSD) in the optimization`)
  if (item.left_out) lines.push(`left out by the filter: ${item.left_out}`)
  lines.push(...item.flags)
  group.addEventListener('click', () => { hideTip(); toggle(item.id) })
  group.addEventListener('keydown', event => {
    if (event.key === 'Enter' || event.key === ' ') { event.preventDefault(); toggle(item.id) }
  })
  group.addEventListener('mousemove', event => showTip(event.clientX, event.clientY, lines))
  group.addEventListener('mouseleave', hideTip)
  group.addEventListener('focus', () => {
    if (!group.matches(':focus-visible')) return
    const box = group.getBoundingClientRect()
    showTip(box.right, box.top, lines)
  })
  group.addEventListener('blur', hideTip)
  return group
}

function showTip(x, y, lines) {
  const tip = $('tip')
  tip.replaceChildren(el('b', {}, lines[0]), ...lines.slice(1).map(line => el('div', {}, line)))
  tip.hidden = false
  tip.style.left = Math.min(x + 14, window.innerWidth - tip.offsetWidth - 8) + 'px'
  tip.style.top = Math.max(8, y - tip.offsetHeight - 10) + 'px'
}

function hideTip() { $('tip').hidden = true }

function drawList() {
  const isomers = Object.fromEntries(state.system.isomers.map(item => [item.iso, item]))
  const entries = [...(level() ? level().entries : [])]
  entries.sort($('order').value === 'energy' ? (a, b) => a.dE - b.dE : (a, b) => a.iso - b.iso || a.conf - b.conf)
  const body = entries.map(item => {
    const slot = slotOf(item.id)
    const box = el('input', { type: 'checkbox', 'aria-label': `isomer ${item.iso} conformer ${item.conf}`,
      onchange: event => { event.preventDefault(); toggle(item.id); drawList() } })
    box.checked = slot >= 0
    return el('tr', {}, el('td', {}, box, ' ', slot >= 0 ? el('span', { class: `chip s${slot}` }, Letters[slot]) : null),
      el('td', {}, descriptor(isomers[item.iso])), el('td', { class: 'num' }, String(item.iso)),
      el('td', { class: 'num' }, String(item.conf), item.source === 'crest' ? el('small', {}, ' CREST') : null), el('td', { class: 'num' }, energy(item.dE)),
      el('td', {}, item.shape || ''), el('td', { class: 'num' }, item.rmsd == null || item.source === 'crest' ? '' : number(item.rmsd, 2)),
      el('td', { class: 'warn' }, [...item.flags, ...(item.left_out ? [`left out: ${item.left_out}`] : [])].join('; ')))
  })
  $('list').replaceChildren(el('table', {}, el('thead', {}, el('tr', {}, el('th', {}, ''), el('th', {}, 'Stereomer'),
    el('th', { class: 'num' }, 'Isomer'), el('th', { class: 'num' }, 'Conformer'),
    el('th', { class: 'num' }, `ΔE, ${$('unit').value}`), el('th', {}, 'Shape'),
    el('th', { class: 'num' }, 'Moved, Å'), el('th', {}, 'Remarks'))), el('tbody', {}, ...body)))
}

function drawEnergies() {
  if (!state.system) return
  const table = $('astable').getAttribute('aria-pressed') === 'true'
  $('diagram').hidden = table
  $('list').hidden = !table
  if (table) drawList()
  else drawDiagram()
  const { status } = state.system
  const notes = [`Relative energy, ${$('unit').value}.`]
  if (state.level === 'UFF') {
    notes.push('UFF ranks conformers of one stereomer; between stereomers it is only a rough guide.')
  }
  for (const [key, text] of [['running', 'optimizations running'], ['failed', 'failed'], ['interrupted', 'interrupted']]) {
    if (status[key]) notes.push(`${status[key]} ${text}.`)
  }
  $('note').textContent = level() ? notes.join(' ') : 'No structures.'
}

/* ---------- comparison table ---------- */

// structures in the order of their letters
const compared = () => state.comparison
  ? [...state.comparison.structures].filter(item => slotOf(item.id) >= 0).sort((a, b) => slotOf(a.id) - slotOf(b.id)) : []

function drawComparison() {
  const box = $('comparison')
  const items = compared()
  if (!items.length) {
    return box.replaceChildren(el('p', { class: 'hint' }, 'Pick two to four structures in the energy diagram to compare them.'))
  }
  const order = items.map(item => state.comparison.structures.indexOf(item))
  const ref = state.comparison.structures[0]
  const row = (name, cell, title) => el('tr', {}, el('th', { scope: 'row', title }, name),
    ...items.map(item => { const val = cell(item); return val instanceof HTMLTableCellElement ? val : el('td', {}, val ?? '') }))
  const heading = text => el('tr', { class: 'head' }, el('th', { colspan: items.length + 1 }, text))
  const fit = (item, val) => item === ref ? '\u2013' : item.fit ? val(item.fit) : '\u2013'
  const head = el('tr', {}, el('th', {}), ...items.map(item => {
    const slot = slotOf(item.id)
    const actions = el('div', { class: 'actions' },
      el('button', { title: item === ref ? 'The others are compared with this structure' : `Compare the others with ${Letters[slot]}`,
        'aria-pressed': item === ref, 'aria-label': `Reference ${Letters[slot]}`, onclick: () => { state.ref = item.id; refresh() } }, 'ref'),
      el('button', { 'aria-label': `Remove ${Letters[slot]}`, title: 'Remove', onclick: () => toggle(item.id) }, '×'))
    return el('th', { scope: 'col' }, el('span', { class: `chip s${slot}` }, Letters[slot]), actions)
  }))
  const names = new Set(items.map(item => item.name))
  const levels = new Set(items.map(item => item.level))
  const alike = items.some(a => items.some(b => a.iso !== b.iso && a.name === b.name && descriptor(a) === descriptor(b)))
  const body = [
    names.size > 1 ? row('Complex', item => item.name) : null,
    row('Stereomer', item => descriptor(item)),
    row('Isomer, conformer', item => `${item.iso}, ${item.conf}${item.source === 'crest' ? ' (CREST)' : ''}`),
    // differences that the name does not tell
    alike ? row('Family code', item => el('small', {}, item.family_code || '')) : null,
    levels.size > 1 ? row('Level', item => item.level) : null,
    row(`ΔE, ${$('unit').value}`, item => item.dE == null ? el('small', {}, item.dE_reason) : item === ref ? '0' : signed(item.dE*energyFactor(), 1)),
    row('RMSD, Å', item => fit(item, val => el('td', {}, number(val.rmsd, 2),
      val.mirrored ? el('small', {}, 'mirror image') : null,
      val.what !== 'molecule' ? el('small', {}, { core: 'common core', sphere: 'metal, donors' }[val.what]) : null)),
      'Lowest RMSD without C–H hydrogens; equivalent atoms are exchanged where this lowers it'),
    row('Sphere RMSD, Å', item => fit(item, val => number(val.rmsd_sphere, 2)), 'Lowest RMSD of the metal and the donor atoms alone'),
    row('Largest shift, Å', item => fit(item, val => el('td', {}, number(val.largest, 2), el('small', {}, val.atom)))),
    row('Atoms matched', item => fit(item, val => `${val.n_matched} of ${val.n}`), 'Atoms closer than 0.5 Å to those of the reference in the picture'),
    row('Shape', item => el('td', {}, item.shape || '\u2013', item.cshm == null ? null : el('small', {}, `CShM ${number(item.cshm, 1)}`)),
      'Nearest ideal polyhedron and the continuous shape measure (0 is ideal)')
  ]
  if (items.some(item => item.selected || item.selected_error)) {
    body.push(row('Selected atoms', item => item.selected
      ? el('td', {}, item.selected.map(i => atomName(item, i)).join(', '),
        item.selected_rmsd == null ? null : el('small', {}, `RMSD ${number(item.selected_rmsd, 2)} Å`))
      : el('small', { class: 'warn' }, `${item.selected_error}: click three atoms of this structure`),
    'The three atoms on which the structures are aligned'))
  }
  if (items.some(item => item.error)) {
    body.push(row('', item => item.error ? el('small', { class: 'warn' }, `${item.placed ? 'No RMSD' : 'No overlay'}: ${item.error}`) : ''))
  }
  if (items.some(item => item.flags.length)) body.push(row('Remarks', item => el('small', { class: 'warn' }, item.flags.join('; '))))
  const starts = items.filter(item => item.start_id != null && slotOf(item.start_id) < 0)
  if (starts.length && state.slots.includes(null)) {
    body.push(row('Before opt.', item => starts.includes(item)
      ? el('button', { title: 'Add the generated structure to the comparison', onclick: () => toggle(item.start_id) }, 'add') : ''))
  }
  const measures = (rows, digits, limit) => rows.map(item => el('tr', {}, el('th', { scope: 'row' }, item.atoms),
    ...order.map(k => {
      const val = item.values[k]
      if (val == null) return el('td', {}, '\u2013')
      const diff = val - item.values[0]
      return el('td', { class: k && Math.abs(diff) >= limit ? 'far' : null }, number(val, digits),
        k ? el('small', {}, signed(diff, digits)) : null)
    })))
  const spread = item => Math.max(0, ...item.values.map(val => val == null ? 0 : Math.abs(val - item.values[0])))
  const angles = [...state.comparison.angles]
  if (items.length > 1) angles.sort((a, b) => spread(b) - spread(a))
  const shown = state.allAngles ? angles : angles.slice(0, 5)
  body.push(heading('Metal–donor distances, Å'), ...measures(state.comparison.distances, 3, 0.05),
    heading(items.length > 1 && angles.length > 5 ? 'Angles, °, largest differences first' : 'Angles, °'), ...measures(shown, 1, 5))
  box.replaceChildren(el('table', {}, el('thead', {}, head), el('tbody', {}, ...body.filter(Boolean))))
  if (angles.length > 5) {
    box.append(el('button', { class: 'more', onclick: () => { state.allAngles = !state.allAngles; drawComparison() } },
      state.allAngles ? 'Show fewer angles' : `Show all ${angles.length} angles`))
  }
}

/* ---------- 3D ---------- */

/* three atoms to align on: those that were clicked in a structure, or the
   partners of them that the server has found */

const picking = () => $('fit').value === 'atoms'
const clicked = id => state.atoms[id] || []
const isComplete = id => clicked(id).length === 3
const atomName = (item, i) => {
  const k = item.donors.indexOf(i)
  return k >= 0 ? item.labels[k] : item.atoms[i][0] === 'X' ? 'centre' : `${item.atoms[i][0]}${i + 1}`
}
const marked = item => clicked(item.id).length || !compared().some(other => isComplete(other.id)) ? clicked(item.id) : item.selected || []

function clickAtom(item, i) {
  const atoms = clicked(item.id)
  // a click on a selected atom removes it, and the fourth atom starts again
  state.atoms[item.id] = atoms.includes(i) ? atoms.filter(j => j !== i) : atoms.length === 3 ? [i] : [...atoms, i]
  if (isComplete(item.id)) return refresh()
  drawPicking()
  drawScene()
}

function drawPicking() {
  $('picking').hidden = !picking() || !compared().length
  $('unpick').hidden = !Object.values(state.atoms).some(atoms => atoms.length)
  const names = item => clicked(item.id).map(i => atomName(item, i)).join(', ')
  const letter = item => Letters[slotOf(item.id)]
  const open = compared().find(item => clicked(item.id).length && !isComplete(item.id))
  const done = compared().filter(item => isComplete(item.id))
  if (open) {
    const n = 3 - clicked(open.id).length
    $('picktext').textContent = `${names(open)} of ${letter(open)}. Click ${n} more atom${n > 1 ? 's' : ''} of ${letter(open)}.`
  } else if (done.length) {
    $('picktext').textContent = `Aligned on ${done.map(item => `${names(item)} of ${letter(item)}`).join(' and ')}.` +
      (compared().length > done.length ? ' To choose the atoms of another structure yourself, click them in the same order.' : '')
  } else $('picktext').textContent = 'Click three atoms of one structure. The same atoms of the others are found automatically.'
}

function addPicking(view, item, color) {
  // until the three atoms are complete, only their structure takes clicks:
  // in an overlay, another one can be in front of it
  const open = compared().find(other => clicked(other.id).length && !isComplete(other.id))
  if (!open || open === item) view.setClickable({ model: -1 }, true, atom => clickAtom(item, atom.serial))
  if (!open || open === item) view.setHoverable({ model: -1 }, true, (atom, one) => {
    if (atom.name3d) return
    atom.name3d = one.addLabel(`${Letters[slotOf(item.id)]}: ${atomName(item, atom.serial)}`, { position: atom, fontSize: 12, fontColor: 'white',
      backgroundColor: '#152238', backgroundOpacity: 0.85, inFront: true, screenOffset: { x: 10, y: -24 } })
  }, (atom, one) => { if (atom.name3d) { one.removeLabel(atom.name3d); delete atom.name3d } })
  marked(item).forEach((i, k) => {
    const [, x, y, z] = item.atoms[i]
    view.addSphere({ center: { x, y, z }, radius: 0.42, color: '#ffd21f', opacity: 0.6 })
    // the partners are at the same place in an overlay
    if (!color || clicked(item.id).length) {
      view.addLabel(String(k + 1), { position: { x, y, z }, fontSize: 13, fontColor: '#152238', backgroundColor: '#ffd21f',
        backgroundOpacity: 0.95, inFront: true, screenOffset: { x: -22, y: 8 } })
    }
  })
}

function addStructure(view, item, color) {
  const minor = new Set($('hydrogens').checked ? [] : item.minor)
  const donors = new Set(item.donors)
  const bonds = item.atoms.map(() => [])
  for (const [i, j] of item.bonds) {
    if (minor.has(i) || minor.has(j)) continue
    // the centre of a haptic ligand is connected with the metal only
    const dummy = item.atoms[i][0] === 'X' ? j : item.atoms[j][0] === 'X' ? i : null
    if (dummy != null && dummy !== item.metal) continue
    bonds[i].push(j)
    bonds[j].push(i)
  }
  const index = {}
  const atoms = []
  item.atoms.forEach((atom, i) => { if (!minor.has(i)) { index[i] = atoms.length; atoms.push(i) } })
  const model = view.addModel()
  model.addAtoms(atoms.map(i => {
    const [symbol, x, y, z] = item.atoms[i]
    return { elem: symbol === 'X' ? 'C' : symbol, x, y, z, serial: i, bonds: bonds[i].map(j => index[j]), bondOrder: bonds[i].map(() => 1) }
  }))
  for (const i of atoms) {
    const symbol = item.atoms[i][0]
    const [tone, radius] = i === item.metal ? [MetalColor, 0.42] : Elements[symbol] || ['#8a90a0', 0.36]
    const style = { stick: { radius: color ? 0.09 : 0.085, color: color || '#a0a5b0' } }
    if (symbol === 'X') style.stick.radius = 0.05
    else if (!color) style.sphere = { radius, color: tone }
    else if (i === item.metal) style.sphere = { radius: 0.34, color: tone }
    // element of the donors in an overlay
    else if (donors.has(i)) style.sphere = { radius: 0.2, color: tone }
    // larger targets for the mouse
    else if (picking() && !state.clean) style.sphere = { radius: 0.17, color }
    model.setStyle({ serial: i }, style)
  }
  if (picking() && !state.clean) addPicking(view, item, color)
  if ($('labels').checked) {
    item.donors.forEach((i, k) => {
      const [, x, y, z] = item.atoms[i]
      view.addLabel(item.labels[k], { position: { x, y, z }, fontSize: 12, fontColor: '#152238', backgroundColor: 'white',
        backgroundOpacity: 0.8, borderThickness: 1, borderColor: color || '#d9dce3', inFront: true, screenOffset: { x: 8, y: 8 } })
    })
  }
}

// name of a structure in the legend and the captions
function title(item) {
  const several = new Set(compared().map(other => other.name)).size > 1
  return `${several ? item.name + ' ' : ''}${descriptor(item)}, isomer ${item.iso}`
}

const visible = () => compared().filter(item => !state.hidden.has(item.id))

function grid(n) {
  // the layout that leaves most room for each structure
  const box = $('grids')
  const [rows, cols] = [[1, n], [n, 1], [2, 2]].filter(([r, c]) => r*c === n)
    .sort((a, b) => Math.min(box.clientWidth/b[1], box.clientHeight/b[0]) - Math.min(box.clientWidth/a[1], box.clientHeight/a[0]))[0]
  const key = `${rows}x${cols}`
  if (!grids[key]) {
    const part = el('div')
    for (const other of Object.values(grids)) other.box.hidden = true
    box.append(part)
    grids[key] = { box: part, rows, cols, views: $3Dmol.createViewerGrid(part, { rows, cols, control_all: true },
      { backgroundColor: 'white', antialias: true }).flat() }
  }
  return grids[key]
}

// camera that shows all atoms, with a given rotation (quaternion)
function fitted(items, rotation, aspect) {
  const [qx, qy, qz, qw] = rotation
  const hidden = $('hydrogens').checked ? () => false : (item, i) => item.minor.includes(i)
  const points = items.flatMap(item => item.atoms.filter((atom, i) => !hidden(item, i)).map(atom => atom.slice(1)))
  const middle = [0, 1, 2].map(k => {
    const values = points.map(point => point[k])
    return (Math.min(...values) + Math.max(...values))/2
  })
  // half of the height that must be seen, for each atom at its own depth
  const tan = Math.tan(10*Math.PI/180)
  let distance = 10
  for (const point of points) {
    const [x, y, z] = point.map((val, k) => val - middle[k])
    const [tx, ty, tz] = [2*(qy*z - qz*y), 2*(qz*x - qx*z), 2*(qx*y - qy*x)]
    const u = x + qw*tx + qy*tz - qz*ty, v = y + qw*ty + qz*tx - qx*tz, w = z + qw*tz + qx*ty - qy*tx
    distance = Math.max(distance, w + (Math.max(Math.abs(v), Math.abs(u)/aspect) + 0.5)*1.12/tan)
  }
  return [...middle.map(val => -val), CameraZ - distance, ...rotation]
}

function drawScene(resized = false) {
  const items = visible()
  $('empty').hidden = items.length > 0
  $('viewer').hidden = state.side
  $('grids').hidden = !state.side
  $('captions').hidden = !state.side
  let views
  if (state.side && items.length) {
    const { box, rows, cols, views: all } = grid(items.length)
    for (const other of Object.values(grids)) other.box.hidden = other.box !== box
    views = all
    views.forEach((one, k) => { one.clear(); addStructure(one, items[k], null) })
    $('captions').style.gridTemplate = `repeat(${rows}, 1fr) / repeat(${cols}, 1fr)`
    $('captions').replaceChildren(...items.map(item => el('div', { class: 'cell' }, el('span', { class: 'pick' },
      el('span', { class: `chip s${slotOf(item.id)}` }, Letters[slotOf(item.id)]), title(item)))))
  } else {
    if (!viewer) viewer = $3Dmol.createViewer($('viewer'), { backgroundColor: 'white', antialias: true })
    views = [viewer]
    viewer.clear()
    // one structure alone is shown with the colours of the elements
    for (const item of items) addStructure(viewer, item, items.length > 1 ? Colors[slotOf(item.id)] : null)
    $('captions').replaceChildren()
  }
  // the camera stays where it is as long as the orientation is the same; in
  // another layout only the rotation is kept
  const old = state.view && state.view.frame === state.frame ? state.view.views[0].getView() : null
  const same = old && !resized && state.view.views[0] === views[0]
  for (const one of views) one.resize()
  if (same) for (const one of views) one.setView(old)
  else if (items.length) {
    const shape = state.side ? grid(items.length) : { rows: 1, cols: 1 }
    const camera = fitted(items, old ? old.slice(4) : [0, 0, 0, 1],
      $('viewer').clientWidth/shape.cols/($('viewer').clientHeight/shape.rows))
    for (const one of views) one.setView(camera)
  }
  for (const one of views) one.render()
  if (items.length) state.view = { frame: state.frame, views }
}

function drawLegend() {
  $('legend').replaceChildren(...compared().map(item => {
    const slot = slotOf(item.id)
    return el('button', { class: 'pick', 'aria-pressed': !state.hidden.has(item.id), title: 'Show or hide',
      onclick: () => { state.hidden.has(item.id) ? state.hidden.delete(item.id) : state.hidden.add(item.id); drawLegend(); drawScene() } },
    el('span', { class: `chip s${slot}` }, Letters[slot]), title(item),
    item.fit && item.fit.placed_mirrored ? ' (mirror image)' : '')
  }))
}

/* ---------- updates ---------- */

function drawAll() {
  drawEnergies()
  drawComparison()
  drawLegend()
  drawPicking()
  drawScene()
}

async function refresh() {
  saveAddress()
  const mine = ++request
  // the first reference defines the orientation of the picture until all
  // structures are removed or another complex is opened
  state.frame = state.ref == null ? null : state.frame ?? state.ref
  const ids = [state.ref, ...picked().filter(id => id !== state.ref)].filter(id => id != null)
  // if the structure with the clicked atoms was removed, their partners stay
  if (state.comparison && !ids.some(isComplete)) {
    const other = state.comparison.structures.find(item => ids.includes(item.id) && item.selected && !clicked(item.id).length)
    if (other) state.atoms[other.id] = other.selected
  }
  for (const id of Object.keys(state.atoms)) if (!ids.includes(Number(id))) delete state.atoms[id]
  const params = { ids: ids.join(), frame: state.frame, fit: $('fit').value, mirror: $('mirror').checked ? 1 : 0 }
  if (picking()) {
    const chosen = ids.filter(isComplete)
    if (chosen.length) params.atoms = chosen.map(id => `${id}:${clicked(id).join('.')}`).join()
    else params.fit = 'part'
  }
  try {
    const data = ids.length ? await get('/api/compare', params) : null
    if (mine !== request) return
    state.comparison = data
  } catch (error) {
    if (mine !== request) return
    say(error.message)
  }
  drawAll()
}

function saveAddress() {
  const params = { name: state.system.name, level: state.level, ids: state.slots.map(id => id ?? '').join(), ref: state.ref ?? '' }
  history.replaceState(null, '', '#' + new URLSearchParams(params))
}

function pickLowest() {
  const lowest = isomersInOrder().map(isomer => isomer.lowest).filter(Boolean).sort((a, b) => a.dE - b.dE)
  state.slots = [0, 1, 2, 3].map(k => k < 2 && lowest[k] ? lowest[k].id : null)
  state.ref = state.slots[0]
}

function showSystem(data, wanted) {
  state.system = data
  const keys = data.levels.map(item => item.key)
  if (!keys.includes(wanted)) {
    // the optimized structures if there are any
    const best = [...data.levels].sort((a, b) => (a.key === 'UFF') - (b.key === 'UFF') || b.entries.length - a.entries.length)[0]
    wanted = best ? best.key : null
  }
  state.level = wanted
  $('level').replaceChildren(...data.levels.map(item => el('option', { value: item.key }, `${item.label} (${item.entries.length})`)))
  $('level').value = wanted
  $('system').value = data.name
  const facts = [`${data.isomers.length} stereomer${data.isomers.length === 1 ? '' : 's'}`]
  if (data.formula) {
    facts.unshift(subscripts(data.formula), `charge ${data.charge.map(charge).join(' / ')}`, `multiplicity ${data.multiplicity.join(' / ')}`)
  }
  $('facts').textContent = facts.join(', ')
  document.title = `${data.name} – EPiC-MACE`
}

async function openSystem(name) {
  try {
    showSystem(await get('/api/system', { name }))
    // structures of another complex stay for a comparison only if chosen again
    pickLowest()
    state.frame = null
    state.atoms = {}
    state.hidden.clear()
    say('')
    refresh()
  } catch (error) { say(error.message) }
}

function showOverview(data) {
  state.overview = data
  $('file').textContent = data.file
  $('system').replaceChildren(...data.systems.map(item => el('option', { value: item.name },
    item.name)))
}

async function poll() {
  if (document.hidden || !state.system) return
  try {
    const { version } = await get('/api/version')
    if (version === state.overview.version) return
    showOverview(await get('/api/overview'))
    showSystem(await get('/api/system', { name: state.system.name }), state.level)
    drawEnergies()
  } catch (error) { say(`The database cannot be read: ${error.message}`) }
}

function changeLevel() {
  const old = level()
  const next = state.system.levels.find(item => item.key === $('level').value)
  // the same conformers at the new level
  const where = item => `${item.iso}/${item.conf}`
  const from = Object.fromEntries(old.entries.map(item => [item.id, where(item)]))
  const to = {}
  for (const item of next.entries) to[where(item)] = to[where(item)] ?? item.id
  const map = id => id == null ? null : to[from[id]]
  const slots = state.slots.map(map)
  if (!slots.includes(undefined)) {
    state.ref = map(state.ref)
    state.slots = slots
    // the atoms have the same numbers
    state.atoms = Object.fromEntries(Object.entries(state.atoms).map(([id, atoms]) => [map(id), atoms]))
    state.hidden.clear()
  }
  state.level = next.key
  refresh()
}

function save(name, href) {
  const link = el('a', { download: name, href })
  document.body.append(link)
  link.click()
  link.remove()
}

function saveXYZ() {
  const text = visible().map(item => {
    const slot = Letters[slotOf(item.id)]
    const atoms = item.atoms.filter(atom => atom[0] !== 'X')
    return [atoms.length, `${slot} ${item.name} iso${item.iso} conf${item.conf} ${descriptor(item)} id=${item.id}`,
      ...atoms.map(([symbol, ...xyz]) => symbol.padEnd(3) + xyz.map(val => val.toFixed(5).padStart(12)).join(''))].join('\n') + '\n'
  }).join('')
  const url = URL.createObjectURL(new Blob([text], { type: 'text/plain' }))
  save(`${state.system.name}_aligned.xyz`, url)
  setTimeout(() => URL.revokeObjectURL(url), 1000)
}

function setSide(side) {
  state.side = side
  $('side').setAttribute('aria-pressed', side)
  $('overlay').setAttribute('aria-pressed', !side)
  drawScene()
}

async function start() {
  $('system').addEventListener('change', event => openSystem(event.target.value))
  $('level').addEventListener('change', changeLevel)
  $('order').addEventListener('change', drawEnergies)
  $('unit').addEventListener('change', () => { drawEnergies(); drawComparison() })
  $('astable').addEventListener('click', () => {
    $('astable').setAttribute('aria-pressed', $('astable').getAttribute('aria-pressed') !== 'true')
    drawEnergies()
  })
  $('fit').addEventListener('change', refresh)
  $('mirror').addEventListener('change', refresh)
  $('unpick').addEventListener('click', () => { state.atoms = {}; state.comparison.structures.forEach(item => { item.selected = null }); refresh() })
  $('hydrogens').addEventListener('change', () => drawScene())
  $('labels').addEventListener('change', () => drawScene())
  $('overlay').addEventListener('click', () => setSide(false))
  $('side').addEventListener('click', () => setSide(true))
  $('reset').addEventListener('click', () => { state.view = null; drawScene() })
  $('png').addEventListener('click', () => {
    if (!state.view) return
    // without the marks of the selected atoms
    state.clean = true
    drawScene()
    save(`${state.system.name}.png`, state.view.views[0].pngURI())
    state.clean = false
    if (picking()) drawScene()
  })
  $('xyz').addEventListener('click', saveXYZ)
  let timer
  window.addEventListener('resize', () => { clearTimeout(timer); timer = setTimeout(() => { drawEnergies(); drawScene(true) }, 150) })
  try {
    const data = await get('/api/overview')
    showOverview(data)
    if (!data.systems.length) return say('The database has no structures of epic-mace yet.')
    const saved = new URLSearchParams(location.hash.slice(1))
    const known = data.systems.some(item => item.name === saved.get('name'))
    if (!known) return openSystem(data.systems[0].name)
    showSystem(await get('/api/system', { name: saved.get('name') }), saved.get('level'))
    const ids = (saved.get('ids') || '').split(',').map(id => /^\d+$/.test(id) ? Number(id) : null)
    if (ids.length === 4 && ids.some(id => id != null)) {
      state.slots = ids
      state.ref = ids.includes(Number(saved.get('ref'))) ? Number(saved.get('ref')) : picked()[0]
    } else pickLowest()
    refresh()
  } catch (error) { say(error.message) }
  finally { setInterval(poll, 5000) }
}

start()
