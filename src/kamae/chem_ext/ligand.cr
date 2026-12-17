module Chem
  # Criteria for classifying a molecule (covalent fragment) as a ligand.
  #
  # Defaults match Schrödinger Maestro `LigandParameters` /
  # `AslLigandSearcher` (min/max heavy atoms, ion/AA/NA flags, and the
  # hard excluded-residue list).
  #
  # TODO: consider a BioLiP/PLIP-style soft filter later (large artifact
  # list; drop only at high copy-count / weak sites) so HEM and true
  # additive-as-substrate cases are not hard-excluded.
  struct LigandCriteria
    # Maestro-padded CCD names, stripped. Do not mutate.
    EXCLUDED_DEFAULT = Set{
      "1PE", "2HT", "2PE", "7PE", "ACT", "ACY", "AKG", "BCT", "BMA", "BME",
      "BOG", "BU3", "BUD", "CAC", "CIT", "CME", "CO3", "DMS", "DTT", "DTV",
      "EDO", "EGL", "EPE", "FMT", "FS3", "FS4", "GBL", "GOL", "GSH", "HEC",
      "HED", "HEM", "IMD", "IOD", "IPA", "MAN", "MES", "MG8", "MLI", "MO6",
      "MPD", "MYR", "NAG", "NCO", "NH3", "NO3", "OCT", "OGA", "OPG", "P2U",
      "PG4", "PGE", "PGO", "PHO", "PLP", "PO4", "POP", "PSE", "PSU", "PTL",
      "SEO", "SGM", "SO4", "SPD", "SPM", "SRT", "SUC", "SUL", "TAM", "TAR",
      "TFA", "TLA", "TPP", "TRS",
    }

    getter min_heavy_atoms : Int32
    getter max_heavy_atoms : Int32
    getter allow_ion_only : Bool
    getter allow_amino_acid_only : Bool
    getter allow_nucleic_acid_only : Bool
    getter excluded_residue_names : Set(String)
    getter included_residue_names : Set(String)

    def initialize(
      @min_heavy_atoms : Int32 = 5,
      @max_heavy_atoms : Int32 = 100,
      @allow_ion_only : Bool = false,
      @allow_amino_acid_only : Bool = true,
      @allow_nucleic_acid_only : Bool = false,
      @excluded_residue_names : Set(String) = EXCLUDED_DEFAULT,
      @included_residue_names : Set(String) = Set(String).new,
    )
    end

    def self.default : self
      new
    end
  end

  struct AtomView
    # Returns `true` if these atoms, taken as one molecule (see
    # `Structure#detect_ligands`), form a ligand according to *criteria*.
    def ligand?(criteria : LigandCriteria = LigandCriteria.default) : Bool
      residues = map(&.residue).uniq!
      return true if residues.any? { |r| criteria.included_residue_names.includes?(r.name.strip) }
      return false if residues.all? { |r| criteria.excluded_residue_names.includes?(r.name.strip) }

      n = count(&.heavy?)
      return false unless criteria.min_heavy_atoms <= n <= criteria.max_heavy_atoms
      return false if residues.all?(&.protein?) && !criteria.allow_amino_acid_only
      return false if residues.all?(&.ion?) && !criteria.allow_ion_only
      return false if residues.all?(&.dna?) && !criteria.allow_nucleic_acid_only

      # A piece of a protein chain (e.g. between unresolved gaps) is not a
      # peptide ligand: every protein residue of its chain(s) must belong
      # to the molecule.
      residues.select(&.protein?).map(&.chain).uniq!.all? do |chain|
        chain.residues.all? { |r| !r.protein? || r.in?(residues) }
      end
    end
  end

  class Structure
    # Splits the structure into molecules and returns those that are
    # ligands (see `AtomView#ligand?`). A molecule is a set of residues
    # joined by covalent bonds; each residue is whole regardless of its
    # internal bonds (e.g. ferrocene, whose Fe–C bonds may be zero-order
    # or dropped by `#guess_bonds`). Solvent and excluded residues are
    # never part of a ligand. Bonds are guessed first when a hetero residue
    # has none.
    def detect_ligands(criteria : LigandCriteria = LigandCriteria.default) : Array(AtomView)
      if missing_hetero_bonds?
        # Connectivity for the whole CT (protein templates are wiped; PrepWizard
        # rebuilds protein Lewis). Heavy-heavy tolerance in chem covers
        # elongated PDB bonds (e.g. 1UYK C–F).
        guess_bonds(perceive_order: false)
        # Nucleotides / phosphates need P=O orders and O charges; perceive on
        # each HET alone so missing ligand hydrogens do not poison the protein.
        assign_hetero_bond_orders_and_charges!
      end

      candidates = residues.reject do |residue|
        name = residue.name.strip
        next false if criteria.included_residue_names.includes?(name)
        residue.solvent? || criteria.excluded_residue_names.includes?(name)
      end.to_set

      visited = Set(Residue).new
      ligands = [] of AtomView
      candidates.each do |residue|
        next if residue.in?(visited)
        visited << residue
        molecule = [residue]
        molecule.each do |res|
          res.atoms.each do |atom|
            atom.bonds.each do |bond|
              other = bond.other(atom).residue
              next if other.in?(visited) || !other.in?(candidates)
              next unless covalent_link?(bond)
              visited << other
              molecule << other
            end
          end
        end
        atoms = AtomView.new(molecule.flat_map(&.atoms.to_a).sort_by!(&.number))
        ligands << atoms if atoms.ligand?(criteria)
      end
      ligands
    end

    # Coordination does not join molecules: zero-order bonds (Maestro) or
    # any bond to a monatomic ion (PDB CONECT records carry no orders).
    private def covalent_link?(bond : Bond) : Bool
      a, b = bond.atoms
      !bond.order.zero? && !monatomic?(a.residue) && !monatomic?(b.residue)
    end

    # Re-perceive bond orders for multi-atom hetero residues in isolation,
    # then copy orders back. Formal charges are copied only for P/O/S so
    # under-valent C/N (missing H in PDB) do not get bogus charges that
    # break Epik/mmlewis (see 1BYQ ADP).
    private def assign_hetero_bond_orders_and_charges! : Nil
      residues.each do |residue|
        next if residue.protein? || residue.solvent?
        next if residue.atoms.any?(&.hydrogen?)
        heavies = residue.atoms.select(&.heavy?)
        next unless heavies.size > 1

        isolated = Structure.build do
          residue.atoms.each { |a| atom a.name, a.pos, element: a.element }
        end
        isolated.guess_bonds(perceive_order: true)
        isolated.guess_formal_charges

        by_name = residue.atoms.to_h { |a| {a.name, a} }
        # Update intra-HET orders in place; keep inter-residue bonds
        # (covalent ligands attached to protein).
        isolated.bonds.each do |bond|
          a, b = bond.atoms
          fa = by_name[a.name]
          fb = by_name[b.name]
          if fa.bonded?(fb)
            fa.bonds[fb].order = bond.order
          else
            fa.bonds.add fb, order: bond.order
          end
        end
        isolated.atoms.each do |a|
          next unless a.element.phosphorus? || a.element.oxygen? || a.element.sulfur?
          by_name[a.name].formal_charge = a.formal_charge
        end
      end
    end

    private def missing_hetero_bonds? : Bool
      residues.any? do |residue|
        next false if residue.protein? || residue.solvent?
        heavies = residue.atoms.select(&.heavy?)
        heavies.size > 1 && heavies.all?(&.bonds.empty?)
      end
    end

    private def monatomic?(residue : Residue) : Bool
      residue.atoms.count(&.heavy?) == 1
    end
  end
end
