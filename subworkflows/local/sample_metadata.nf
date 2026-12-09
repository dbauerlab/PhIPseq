// Sample metadata and plot roles: functions used by main.nf's input checks.
//
// The metadata sheet (--samples_meta) is a CSV with one row per sample and any
// columns; one of them (--meta_id_col, default `sample`) holds the tc_ids of
// samples.tsv. Which columns the figures use is set by params:
//
//   colour_by  one or more columns; every figure is drawn once per column
//   split_by   optional, one column: figures for all samples, then one set
//              per value in figures/<value>/
//   group_by   sample order (default: split_by, then the first colour_by)
//   style_by   line style / marker shape key (default: split_by in the
//              all-samples figures, replicate within a split)
//
// buildSamplePlan() cleans the sheet, checks it against samples.tsv and the
// roles, and writes two files that every bin/ figure tool reads:
//
//   sample_table_<md5>.csv  samples.tsv merged with the metadata, one row per
//                           sample in plotting order, plus a `replicate`
//                           column. Published as results/sample_metadata.csv.
//   plot_config_<md5>.json  the roles, each role column's level order, the
//                           colour overrides and the figure groups.
//
// All the metadata logic lives here, so the Python tools only read what it
// decided and cannot disagree with it about blanks, whitespace or order.

import groovy.json.JsonOutput

// The level that blank and missing values become.
def naLevel() { 'NA' }

// Cell values that mean "no value". Compared after trimming whitespace.
def missingValues() { ['', 'NA', 'N/A', 'NaN', 'nan'] }

// Qualitative matplotlib palettes for the second, third, ... colour_by
// columns, with how many colours each holds (the first column uses tab20).
def laterPalettes() { [['Dark2', 8], ['Set1', 9], ['Accent', 8], ['Set2', 8]] }

// Columns the merged table already has, which a metadata column may not reuse.
def reservedColumns() { ['tc_id', 'sample_prefix', 'replicate'] }

// A role param as a list of column names. Accepts a YAML list, or a string
// with commas between names (as given on the command line); null -> [].
// "null", "false" and "" also mean unset (--split_by null on the command line
// arrives as the string "null").
def roleList(value) {
    if (value == null || value == false || value.toString().trim() in ['null', 'false', '']) return []
    def items = value instanceof Collection ? value : value.toString().tokenize(',')
    return items.collect { it.toString().trim() }.findAll { it }
}

// A value made safe for a folder or file name: every run of characters other
// than letters, digits and . _ + - becomes one underscore ("B17 s/n 0.56" ->
// "B17_s_n_0.56").
def safeName(text) {
    def s = text.toString().replaceAll(/[^A-Za-z0-9._+-]+/, '_').replaceAll(/^_+|_+$/, '')
    return (s in ['', '.', '..']) ? '_' : s
}

// One cell, trimmed; missing values become the NA level.
def cleanValue(value) {
    def s = value == null ? '' : value.toString().trim()
    return s in missingValues() ? naLevel() : s
}

// Parse CSV text (RFC 4180: quoted fields may hold commas, newlines and
// doubled quotes) into a list of rows, each a list of strings. Nextflow's
// splitCsv does not handle quoted commas, which Excel writes.
def parseCsv(String text) {
    if (text.startsWith('﻿')) text = text.substring(1)  // Excel's byte-order mark
    def rows = []
    def row = []
    def field = new StringBuilder()
    boolean quoted = false
    int i = 0
    while (i < text.length()) {
        char c = text.charAt(i)
        if (quoted) {
            if (c == '"' as char) {
                if (i + 1 < text.length() && text.charAt(i + 1) == '"' as char) { field.append('"'); i++ }
                else quoted = false
            } else field.append(c)
        } else if (c == '"' as char) {
            quoted = true
        } else if (c == ',' as char) {
            row << field.toString(); field.setLength(0)
        } else if (c == '\n' as char || c == '\r' as char) {
            if (c == '\r' as char && i + 1 < text.length() && text.charAt(i + 1) == '\n' as char) i++
            row << field.toString(); field.setLength(0)
            rows << row; row = []
        } else field.append(c)
        i++
    }
    if (field.length() > 0 || row) { row << field.toString(); rows << row }
    // Drop blank lines (every field empty), e.g. a trailing empty line.
    return rows.findAll { r -> r.any { it.trim() } }
}

// One CSV field, quoted when it holds a comma, quote or line break.
def csvField(value) {
    def s = value.toString()
    return (s.contains(',') || s.contains('"') || s.contains('\n') || s.contains('\r')) ?
        '"' + s.replace('"', '""') + '"' : s
}

// A file in <workDir>/inputs/ named by its content, so a rerun reuses it and
// -resume is unaffected.
def contentFile(prefix, suffix, text) {
    def f = file("${workflow.workDir}/inputs/${prefix}_${text.md5()}.${suffix}")
    if (!f.exists()) {
        f.parent.mkdirs()
        f.setText(text, 'UTF-8')
    }
    return f
}

// Read the metadata sheet. Returns [columns, rows], rows as maps column ->
// cleaned value; header names are trimmed. Problems are added to errors.
def readMetadata(path, errors) {
    def lines = parseCsv(file(path, checkIfExists: true).getText('UTF-8'))
    if (!lines) { errors << "${path} is empty"; return [[], []] }
    def header = lines[0].collect { it.trim() }
    if (header.any { !it }) errors << "${path}: a column has no name in the header line"
    def dup_cols = header.countBy { it }.findAll { k, v -> v > 1 }.keySet()
    if (dup_cols) errors << "${path}: duplicate column name(s): ${dup_cols.join(', ')}"
    def rows = []
    lines.drop(1).eachWithIndex { line, i ->
        if (line.size() > header.size())
            errors << "${path} line ${i + 2}: ${line.size()} fields but the header has ${header.size()}"
        def m = [:]
        header.eachWithIndex { col, j -> m[col] = cleanValue(j < line.size() ? line[j] : null) }
        rows << m
    }
    return [header, rows]
}

// The order of a column's levels: those listed in params.level_order[col]
// first (in that order), then the rest -- alphabetical for the split_by column
// (as the figure folders were always ordered), else in order of first
// appearance -- and NA last. `values` are the column's values in sheet order.
def levelOrder(col, values, split_col) {
    def present = values.unique(false)
    def listed = roleList(params.level_order?.get(col))
    listed.findAll { !(it in present) }.each { log.warn "level_order ${col}: no value '${it}' in the sheet" }
    def given = listed.findAll { it in present }
    def rest = present.findAll { !(it in given) && it != naLevel() }
    if (col == split_col) rest = rest.sort(false)
    def order = given + rest
    if (naLevel() in present && !(naLevel() in given)) order << naLevel()
    return order
}

// Clean and check the metadata against the sample sheet and the plot roles,
// then write the sample table and plot config (see the top of this file).
//   rows:        samples.tsv rows (maps), in sheet order
//   sample_cols: samples.tsv's columns
//   errors:      list that problems are added to
// Returns a map: table, config (the two files), groups (figure group names,
// "all" first), colours (one [index, column, suffix] map per colour_by
// column) and summary (one line for the log). On errors, returns null.
def buildSamplePlan(rows, sample_cols, errors) {
    def id_col = params.meta_id_col
    def (meta_cols, meta_rows) = readMetadata(params.samples_meta, errors)
    if (errors) return null

    // --- The metadata sheet itself ----------------------------------------
    if (!(id_col in meta_cols)) {
        errors << "${params.samples_meta} has no '${id_col}' column (set --meta_id_col to the column holding the tc_ids)"
        return null
    }
    meta_cols = meta_cols - [id_col]
    meta_rows.eachWithIndex { m, i ->
        if (m[id_col] == naLevel()) errors << "${params.samples_meta} line ${i + 2}: no ${id_col}"
    }
    def dup_ids = meta_rows*.get(id_col).countBy { it }.findAll { k, v -> v > 1 }.keySet()
    if (dup_ids) errors << "duplicate ${id_col} in ${params.samples_meta}: ${dup_ids.join(', ')}"
    def clash = meta_cols.intersect(reservedColumns())
    if (clash) errors << "${params.samples_meta}: column(s) ${clash.join(', ')} clash with the pipeline's own; rename them"
    def meta_by_id = meta_rows.collectEntries { [(it[id_col]): it] }

    // Every sample needs a metadata row. A metadata `library` column must
    // agree with samples.tsv; it is then dropped (samples.tsv's is kept).
    rows.each { r ->
        def m = meta_by_id[r.tc_id]
        if (!m) errors << "${r.tc_id}: no row in ${params.samples_meta}"
        else if ('library' in meta_cols && m.library != r.library)
            errors << "${r.tc_id}: library '${m.library}' in ${params.samples_meta} but '${r.library}' in ${params.samples}"
    }
    meta_cols = meta_cols - sample_cols
    if (errors) return null

    // --- Roles --------------------------------------------------------------
    def colour = roleList(params.colour_by)
    def split = roleList(params.split_by)
    def style = roleList(params.style_by)
    if (!colour) errors << "--colour_by is required: the samples_meta column(s) to colour figures by " +
                           "(e.g. colour_by: treatment; add split_by: ip for the per-ip figures of earlier runs)"
    if (split.size() > 1) errors << "--split_by takes one column, got ${split.join(', ')}"
    if (style.size() > 1) errors << "--style_by takes one column, got ${style.join(', ')}"
    def dup_colour = colour.countBy { it }.findAll { k, v -> v > 1 }.keySet()
    if (dup_colour) errors << "--colour_by lists ${dup_colour.join(', ')} more than once"
    if (errors) return null
    def split_col = split ? split[0] : null
    def style_col = style ? style[0] : null
    def group = roleList(params.group_by) ?: ([split_col, colour[0]] - [null]).unique()

    def available = sample_cols + meta_cols
    def check = { role, cols, extra = [] ->
        cols.findAll { !(it in available + extra) }.each {
            errors << "--${role}: no column '${it}' in ${params.samples_meta} or ${params.samples} " +
                      "(columns: ${available.join(', ')})"
        }
    }
    check('colour_by', colour)
    check('split_by', split)
    check('group_by', group)
    check('style_by', style, ['replicate'])
    if (errors) return null

    // Colour overrides: {column: {level: colour}}. The old treatment_colors
    // param is the overrides for a `treatment` column.
    def overrides = [:]
    (params.colours ?: [:]).each { col, m ->
        if (!(m instanceof Map)) errors << "--colours: '${col}' must map levels to colours, e.g. colours: {${col}: {level: red}}"
        else overrides[col.toString()] = m.collectEntries { k, v -> [(k.toString().trim()): v.toString()] }
    }
    if (params.treatment_colors) {
        log.warn "treatment_colors is deprecated: use colours: {treatment: {...}}"
        overrides.treatment = params.treatment_colors.collectEntries { k, v -> [(k.toString().trim()): v.toString()] } +
                              (overrides.treatment ?: [:])
    }
    overrides.keySet().findAll { !(it in colour) }.each {
        log.warn "colours: '${it}' is not a colour_by column; its colours are not used"
    }

    // --- Merged table, level orders, plotting order -------------------------
    // Values of a column across its whole source sheet (all metadata rows,
    // including samples not in this run, so colours stay the same in every
    // subset), in sheet order.
    def sourceValues = { col ->
        col in sample_cols ? rows.collect { it[col].toString() } : meta_rows.collect { it[col] }
    }
    def role_cols = (colour + split + group + style - ['replicate']).unique()
    def levels = role_cols.collectEntries { [(it): levelOrder(it, sourceValues(it), split_col)] }

    def table = rows.collect { r ->
        def t = [:]
        sample_cols.each { t[it] = r[it].toString() }
        meta_cols.each { t[it] = meta_by_id[r.tc_id][it] }
        t
    }
    // Sort by the group_by columns' level order, then samples.tsv order.
    def indexed = table.withIndex()
    indexed.sort { a, b ->
        for (col in group) {
            def c = levels[col].indexOf(a[0][col]) <=> levels[col].indexOf(b[0][col])
            if (c) return c
        }
        return a[1] <=> b[1]
    }
    table = indexed.collect { it[0] }
    // Replicate: 1, 2, ... among samples sharing every split_by and group_by value.
    def seen = [:].withDefault { 0 }
    def rep_cols = ([split_col] + group - [null]).unique()
    table.each { t -> t.replicate = (++seen[rep_cols.collect { t[it] }]).toString() }

    // --- Figure groups and colour columns -----------------------------------
    def groups = [[name: 'all', value: null]]
    if (split_col) {
        def present = table*.get(split_col).unique()
        levels[split_col].findAll { it in present }.each { groups << [name: safeName(it), value: it] }
        groups.drop(1).findAll { it.name == 'all' }.each {
            errors << "--split_by ${split_col}: value '${it.value}' would be written to the all-samples folder; rename it"
        }
        groups.drop(1).groupBy { it.name }.findAll { k, v -> v.size() > 1 }.each { k, v ->
            errors << "--split_by ${split_col}: values ${v*.value.collect { "'${it}'" }.join(', ')} all become folder '${k}'"
        }
    }
    // Palette per colour column: the first gets tab20; later ones a palette
    // of clearly different colours (Dark2, Set1, Accent, Set2 in turn), so
    // one colour never means two things in strips side by side. A column
    // with more levels than its palette holds gets the 20-colour tab20b.
    def colours = colour.withIndex().collect { col, i ->
        def n = levels[col].count { it != naLevel() }
        def palette = 'tab20'
        if (i > 0) {
            def (name, size) = laterPalettes()[(i - 1) % laterPalettes().size()]
            palette = n <= size ? name : 'tab20b'
        }
        [index: i, column: col, suffix: colour.size() > 1 ? "_by_${safeName(col)}" : '', palette: palette]
    }
    colours.groupBy { it.suffix }.findAll { k, v -> v.size() > 1 }.each { k, v ->
        errors << "--colour_by: columns ${v*.column.join(', ')} give the same file name suffix '${k}'"
    }
    overrides.each { col, m ->
        if (col in colour) m.keySet().findAll { !(it in levels[col]) }.each {
            log.warn "colours ${col}: no value '${it}' in the sheet; its colour is not used"
        }
    }
    colour.each { col ->
        def n = levels[col].count { it != naLevel() }
        if (n > 20) log.warn "colour_by ${col}: ${n} levels, but the palette has 20 colours, so some repeat"
    }
    if (errors) return null

    def top_detected = topDetectedPlan(table, colour, levels, sample_cols, meta_cols, sourceValues, errors)
    if (errors) return null

    // --- Write the two files ------------------------------------------------
    def columns = sample_cols + meta_cols + ['replicate']
    def csv = ([columns] + table.collect { t -> columns.collect { t[it] } })
        .collect { line -> line.collect { csvField(it) }.join(',') }.join('\n') + '\n'
    def config = [
        colour_by    : colours.collect { [column: it.column, suffix: it.suffix, palette: it.palette] },
        split_by     : split_col,
        group_by     : group,
        style_by     : style_col,
        levels       : levels,
        colours      : overrides,
        groups       : groups,
        // Role columns copied into the output tables, where ip and treatment
        // used to be: split_by, then each colour_by column.
        table_columns: (([split_col] + colour - [null]).unique() - ['tc_id', 'library']),
    ]
    // Only when the step is on, so the config (and every task that reads
    // it) is unchanged for runs without it.
    if (top_detected) config.top_detected = top_detected
    def summary = "colour by ${colour.join(', ')}" + (split_col ? "; split by ${split_col}" : '') +
                  "; order by ${group.join(', ')}" + (style_col ? "; style by ${style_col}" : '')
    def td_summary = top_detected ?
        "${top_detected.column}: ${top_detected.treatments.size()} treatment(s) vs " +
        "${top_detected.control.join(' + ')}; ${table.size() - top_detected.samples.size()} sample(s) excluded" : null
    return [
        table       : contentFile('sample_table', 'csv', csv),
        config      : contentFile('plot_config', 'json', JsonOutput.prettyPrint(JsonOutput.toJson(config)) + '\n'),
        groups      : groups*.name,
        colours     : colours,
        summary     : summary,
        top_detected: td_summary,
    ]
}

// The top-detected heatmaps (top_peptides.py detected): which column holds
// the treatments, which of its levels are the control, which samples take
// part and which treatments get a heatmap. Returns null when
// --top_detected_control is unset (the step is off).
//   table:       merged sample rows, in plotting order
//   colour:      the colour_by columns
//   levels:      each role column's level order
//   sample_cols, meta_cols: the two sheets' columns
//   sourceValues: closure giving a column's values across its whole sheet
//   errors:      list that problems are added to
// Returns a map: column, control (levels), samples (tc_ids kept after
// --top_detected_exclude_samples, in plotting order) and treatments (one
// [value, name] map per non-control level with kept samples; name is the
// file-name-safe form of the value).
def topDetectedPlan(table, colour, levels, sample_cols, meta_cols, sourceValues, errors) {
    def control = roleList(params.top_detected_control)
    if (!control) return null

    def by = roleList(params.top_detected_by)
    if (by.size() > 1) { errors << "--top_detected_by takes one column, got ${by.join(', ')}"; return null }
    def col = by ? by[0] : colour[0]
    if (!(col in colour)) {
        errors << "--top_detected_by ${col}: must be one of the colour_by columns (${colour.join(', ')})"
        return null
    }
    control.findAll { !(it in levels[col]) }.each {
        errors << "--top_detected_control: no value '${it}' in column ${col} (values: ${levels[col].join(', ')})"
    }
    if (naLevel() in control) errors << "--top_detected_control: the ${naLevel()} level cannot be the control"

    // Samples to leave out: {column: [values]}; a sample is dropped when any
    // listed column holds one of its listed values. Values are compared
    // cleaned (trimmed, blanks -> NA), as they are in the table.
    def exclude = [:]
    def ex = params.top_detected_exclude_samples ?: [:]
    if (!(ex instanceof Map)) {
        errors << "--top_detected_exclude_samples must map columns to values, e.g. {include: [N]}"
        return null
    }
    ex.each { c, vals ->
        def name = c.toString().trim()
        if (!(name in sample_cols + meta_cols)) {
            errors << "--top_detected_exclude_samples: no column '${name}' in ${params.samples_meta} or ${params.samples}"
            return
        }
        def values = (vals instanceof Collection ? vals : [vals]).collect { cleanValue(it) }
        def present = sourceValues(name).collect { cleanValue(it) }
        values.findAll { !(it in present) }.each { log.warn "top_detected_exclude_samples ${name}: no value '${it}' in the sheet" }
        exclude[name] = values
    }
    if (errors) return null

    def kept = table.findAll { t -> !exclude.any { c, vals -> cleanValue(t[c]) in vals } }
    if (!kept.any { it[col] in control })
        errors << "--top_detected_control ${control.join(', ')}: no ${col} sample of the run is left after " +
                  "--top_detected_exclude_samples"

    // Every other level that still has samples, in level order; NA is left out.
    def kept_levels = kept*.get(col).unique()
    def treatments = levels[col].findAll { it in kept_levels && !(it in control) && it != naLevel() }
                                .collect { [value: it, name: safeName(it)] }
    treatments.groupBy { it.name }.findAll { k, v -> v.size() > 1 }.each { k, v ->
        errors << "--top_detected_by ${col}: values ${v*.value.collect { "'${it}'" }.join(', ')} " +
                  "all become file name top_detected_${k}.png"
    }
    if (!treatments) log.warn "top_detected_control: no ${col} value other than the control has samples; no heatmaps drawn"
    if (errors) return null
    return [column: col, control: control, samples: kept*.tc_id, treatments: treatments]
}
