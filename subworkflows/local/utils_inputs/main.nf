/*
================================================================================
    Sample-sheet parsing and validation
    Runs at launch, so sheet errors stop the run before any job is submitted.
================================================================================
*/

// Names used in file names, cell metadata and Demuxalot doublet labels ("a+b")
def checkName(name, what) {
    if (!name) {
        error("Empty ${what} name")
    }
    ['+', '__', ';', ',', ' '].each { bad ->
        if (name.contains(bad)) {
            error("${what} '${name}' must not contain '${bad}'")
        }
    }
}

def readSheet(path, required, sheet) {
    if (!path) {
        error("${sheet} is required")
    }
    def rows = file(path, checkIfExists: true).splitCsv(header: true, strip: true)
    if (!rows) {
        error("${sheet}: no rows in ${path}")
    }
    def missing = required - rows[0].keySet()
    if (missing) {
        error("${sheet}: missing column(s) ${missing.join(', ')}")
    }
    return rows
}

/*
 * --genomes: species,fasta,gtf -> list of rows
 */
def readGenomes(path) {
    def rows = readSheet(path, ['species', 'fasta', 'gtf'], '--genomes')
    rows.each { row ->
        checkName(row.species, 'species')
        if (!row.fasta || !row.gtf) {
            error("--genomes: fasta and gtf are required for species '${row.species}'")
        }
    }
    def dups = rows.countBy { row -> row.species }.findAll { _species, n -> n > 1 }.keySet()
    if (dups) {
        error("--genomes: duplicated species ${dups.join(', ')}")
    }
    return rows
}

/*
 * --libraries: library,fastq_1,fastq_2 (one row per FASTQ pair; lanes repeat the library)
 * -> [ [meta(id, index), [fastq_1, ...], [fastq_2, ...]], ... ]
 * index = position after sorting by library name = N in the comb cell ID suffix __s<N>
 */
def readLibraries(path) {
    def rows = readSheet(path, ['library', 'fastq_1'], '--libraries')
    def pairs = rows.collect { row ->
        if (!row.library || !row.fastq_1) {
            error("--libraries: library and fastq_1 are required (row: ${row})")
        }
        def fq2 = row.fastq_2
        if (!fq2) {
            // Replace only the last _R1 before _001 / the extension
            fq2 = row.fastq_1.replaceFirst(/_R1((?:_001)?\.f(?:ast)?q(?:\.gz)?)$/, '_R2$1')
            if (fq2 == row.fastq_1) {
                error("--libraries: cannot derive fastq_2 from '${row.fastq_1}' (expected ..._R1[_001].fastq.gz)")
            }
        }
        [row.library, file(row.fastq_1, checkIfExists: true), file(fq2, checkIfExists: true)]
    }
    def names = pairs.collect { pair -> pair[0] }.unique().sort()
    return names.indexed().collect { i, name ->
        def lib = pairs.findAll { pair -> pair[0] == name }
        [[id: name, index: i + 1], lib.collect { pair -> pair[1] }, lib.collect { pair -> pair[2] }]
    }
}

/*
 * --donors: donor,species[,vcf_id][,metadata...] -> list of rows (vcf_id filled in)
 */
def readDonors(path, genomes) {
    if (!path) {
        return []
    }
    def rows = readSheet(path, ['donor', 'species'], '--donors')
    def species = genomes.collect { row -> row.species }
    rows.each { row ->
        checkName(row.donor, 'donor')
        if (!(row.species in species)) {
            error("--donors: species '${row.species}' of donor '${row.donor}' is not in --genomes (${species.join(', ')})")
        }
        row.vcf_id = row.vcf_id ?: row.donor
    }
    def dups = rows.countBy { row -> row.donor }.findAll { _donor, n -> n > 1 }.keySet()
    if (dups) {
        error("--donors: duplicated donor(s) ${dups.join(', ')}")
    }
    return rows
}

/*
 * --samples: sample,wells[,donors][,covariates...] -> list of rows with donor_list
 */
def readSamples(path, donors, donorGroup) {
    def rows = readSheet(path, ['sample', 'wells'], '--samples')
    def known = donors.collect { row -> row.donor }
    if (donorGroup && !(donorGroup in rows[0].keySet())) {
        error("--donor_group '${donorGroup}' is not a column of --samples")
    }
    rows.each { row ->
        checkName(row.sample, 'sample')
        if (!row.wells) {
            error("--samples: no wells for sample '${row.sample}'")
        }
        row.donor_list = (row.donors ?: '').tokenize(';').collect { name -> name.trim() }.findAll { name -> name }
        def unknown = row.donor_list - known
        if (unknown) {
            error("--samples: donor(s) ${unknown.join(', ')} of sample '${row.sample}' are not in --donors")
        }
    }
    def dups = rows.countBy { row -> row.sample }.findAll { _sample, n -> n > 1 }.keySet()
    if (dups) {
        error("--samples: duplicated sample(s) ${dups.join(', ')}")
    }
    return rows
}

/*
 * Extra columns of --samples / --donors go into the cell metadata: they must not clash
 * with each other or with columns written by split-pipe / this pipeline.
 */
def isReservedColumn(col) {
    def reserved = ['sample', 'species', 'wells', 'donors', 'donor', 'vcf_id', 'donor_list', 'donor_group',
                    'library', 'library_index', 'demux', 'gene_count', 'tscp_count', 'mread_count']
    return col in reserved || col ==~ /^bc\d+_(wind|well)$/ || col ==~ /.*_(gene|tscp|mread)_count$/ || col.startsWith('demux_')
}

def checkMetadataColumns(samples, donors) {
    def sampleCols = samples[0].keySet() - ['sample', 'wells', 'donors', 'donor_list']
    def donorCols = donors ? donors[0].keySet() - ['donor', 'species', 'vcf_id'] : []
    def clashes = (sampleCols + donorCols).findAll { col -> isReservedColumn(col) } + sampleCols.intersect(donorCols)
    if (clashes) {
        error("Metadata column name(s) clash with reserved or duplicated names: ${clashes.unique().join(', ')}")
    }
}

/*
 * Donor groups: samples demultiplexed together.
 *   --donor_group <col>: samples with the same value; they must list the same donors
 *   otherwise:          samples with identical donor lists, named group1..N
 * Returns one row per (group, species): mode 'demux' (>1 donor) or 'single' (assigned directly).
 * Sets row.donor_group on the samples.
 */
def resolveDonorGroups(samples, donors, donorGroup, hasVcf) {
    def donorByName = donors.collectEntries { row -> [row.donor, row] }
    def groups = [:]
    def autoIds = [:]
    samples.findAll { row -> row.donor_list }.each { row ->
        def id
        if (donorGroup) {
            id = row[donorGroup]
            checkName(id, "donor group (column '${donorGroup}')")
        } else {
            def key = row.donor_list.toSorted().join(';')
            id = autoIds.get(key) ?: "group${autoIds.size() + 1}"
            autoIds[key] = id
        }
        def group = groups.get(id) ?: [samples: [], donors: row.donor_list]
        if (group.donors.toSet() != row.donor_list.toSet()) {
            error("Samples of donor group '${id}' list different donors: '${group.samples[0]}' (${group.donors.join(';')}) vs '${row.sample}' (${row.donor_list.join(';')})")
        }
        group.samples << row.sample
        groups[id] = group
        row.donor_group = id
    }

    def plan = []
    groups.each { id, group ->
        group.donors.groupBy { name -> donorByName[name].species }.each { species, names ->
            plan << [
                donor_group: id,
                species: species,
                mode: names.size() > 1 ? 'demux' : 'single',
                donors: names,
                vcf_ids: names.collect { name -> donorByName[name].vcf_id },
                samples: group.samples,
            ]
        }
    }
    def demuxSpecies = plan.findAll { row -> row.mode == 'demux' }.collect { row -> row.species }.unique()
    if (demuxSpecies.size() > 1) {
        error("Genetic demultiplexing is supported for one species per run; found ${demuxSpecies.join(', ')}")
    }
    if (demuxSpecies && !hasVcf) {
        error("--vcf is required: donor group(s) with several ${demuxSpecies[0]} donors need genetic demultiplexing")
    }
    return plan
}

/*
 * Tables handed to the scripts
 */
def groupsTable(plan) {
    def lines = ['donor_group\tspecies\tmode\tdonors\tvcf_ids\tsamples']
    plan.each { row ->
        lines << [row.donor_group, row.species, row.mode, row.donors.join(';'), row.vcf_ids.join(';'), row.samples.join(';')].join('\t')
    }
    return lines.join('\n') + '\n'
}

def librariesTable(libraries) {
    return (['library_index\tlibrary'] + libraries.collect { lib -> "${lib[0].index}\t${lib[0].id}" }).join('\n') + '\n'
}

// split-pipe --samp_list: "<sample> <wells>", wells joined with ',' (split-pipe syntax)
def sampleListTable(samples) {
    return samples.collect { row -> "${row.sample} ${row.wells.replaceAll(/\s/, '').replace(';', ',')}" }.join('\n') + '\n'
}
