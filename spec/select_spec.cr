require "spec"
require "../src/kamae"

private def vec3(x : Number, y : Number, z : Number) : Chem::Spatial::Vec3
  Chem::Spatial::Vec3.new(x.to_f, y.to_f, z.to_f)
end

# Polyalanine along x with explicit peptide C–N bonds (Structure.build does not
# add them). Optional *bb_shift* moves residue *shift_res* backbone atoms.
private def make_polyala(
  length : Int32,
  *,
  chain : Char = 'A',
  bb_shift : Chem::Spatial::Vec3? = nil,
  shift_res : Int32 = 0,
  ligand_at : Chem::Spatial::Vec3? = nil,
) : Chem::Structure
  structure = Chem::Structure.build do |builder|
    builder.chain chain do
      length.times do |k|
        n = k + 1
        x = 3.8 * k
        shift = (bb_shift && n == shift_res) ? bb_shift : vec3(0, 0, 0)
        builder.residue "ALA", n do
          builder.atom "N", vec3(x, 0, 0) + shift
          builder.atom "CA", vec3(x + 1.46, 0, 0) + shift
          builder.atom "C", vec3(x + 1.99, 1.42, 0) + shift
          builder.atom "O", vec3(x + 1.73, 2.62, 0) + shift
          builder.atom "CB", vec3(x + 2.0, -1.2, 0) + shift
        end
      end
    end
    if pos = ligand_at
      builder.chain 'L' do
        # ≥5 heavy atoms so Chem::LigandCriteria.default accepts the fragment
        builder.residue "LIG", 1 do
          6.times { |i| builder.atom "C#{i + 1}", pos + vec3(1.4 * i, 0, 0) }
        end
      end
    end
  end
  structure.residues.select(&.protein?).each_cons(2) do |(a, b)|
    next unless a.chain == b.chain
    ca = a.atoms.find! { |at| at.name == "C" }
    nb = b.atoms.find! { |at| at.name == "N" }
    ca.bonds.add nb
  end
  structure
end

private def rid(n : Int32, chain : Char = 'A') : Kamae::ResId
  Kamae::ResId.new(chain, n)
end

private def sorted_groups(groups : Array(Array(Kamae::ResId))) : Array(Array(String))
  groups.map { |g| g.map(&.to_s).sort }.sort_by(&.first)
end

module Kamae
  describe "connect_fingerprint_residues" do
    it "joins candidates through a non-fingerprint site bridge" do
      ref = make_polyala(5)
      candidates = [rid(1), rid(3)]
      fingerprint = Set{rid(1), rid(3)}
      site = Set{rid(1), rid(2), rid(3)}
      groups = connect_fingerprint_residues(candidates, ref, fingerprint, site)
      sorted_groups(groups).should eq [["A:1", "A:3"]]
    end

    it "joins candidates with one non-site residue between them" do
      ref = make_polyala(5)
      candidates = [rid(1), rid(4)]
      fingerprint = Set{rid(1), rid(4)}
      site = Set{rid(1), rid(3), rid(4)} # 2 is non-site
      groups = connect_fingerprint_residues(candidates, ref, fingerprint, site)
      sorted_groups(groups).should eq [["A:1", "A:4"]]
    end

    it "does not join when two non-site residues lie between candidates" do
      ref = make_polyala(6)
      candidates = [rid(1), rid(6)]
      fingerprint = Set{rid(1), rid(6)}
      site = Set{rid(1), rid(6)} # 2..5 are non-site
      groups = connect_fingerprint_residues(candidates, ref, fingerprint, site)
      sorted_groups(groups).should eq [["A:1"], ["A:6"]]
    end

    it "clears the path at a non-candidate fingerprint residue" do
      ref = make_polyala(5)
      candidates = [rid(1), rid(5)]
      fingerprint = Set{rid(1), rid(3), rid(5)} # 3 breaks the path
      site = Set{rid(1), rid(2), rid(3), rid(4), rid(5)}
      groups = connect_fingerprint_residues(candidates, ref, fingerprint, site)
      sorted_groups(groups).should eq [["A:1"], ["A:5"]]
    end

    it "clears the path at a chain break" do
      ref = make_polyala(4)
      # break bond between 2 and 3
      r2 = ref.dig(rid(2))
      r3 = ref.dig(rid(3))
      c = r2.atoms.find! { |at| at.name == "C" }
      n = r3.atoms.find! { |at| at.name == "N" }
      c.bonds.delete n

      candidates = [rid(1), rid(2), rid(3), rid(4)]
      fingerprint = Set.new(candidates)
      site = Set.new(candidates)
      groups = connect_fingerprint_residues(candidates, ref, fingerprint, site)
      sorted_groups(groups).should eq [["A:1", "A:2"], ["A:3", "A:4"]]
    end
  end

  describe "analyze_backbone_mobility" do
    it "marks a residue mobile when the backbone has more than one state" do
      a = make_polyala(3, ligand_at: vec3(3.8, 0, 2.0))
      b = make_polyala(3, bb_shift: vec3(0, 0, 4.0), shift_res: 2, ligand_at: vec3(3.8, 0, 2.0))
      frame = a

      site = [rid(1), rid(2), rid(3)]
      analysis = analyze_backbone_mobility([a, b], site, site, frame)
      mob = analysis.residues.find! { |m| m.resid == rid(2) }
      mob.mobile.should be_true
      mob.ligand_contact.should be_true
    end

    it "does not mark a residue mobile when the backbone stays in one state" do
      a = make_polyala(3, ligand_at: vec3(3.8, 0, 2.0))
      # Side chain moved, backbone fixed — not backbone-mobile.
      b = make_polyala(3, ligand_at: vec3(3.8, 0, 2.0))
      b.dig(rid(2))["CB"].pos += vec3(0, 0, 5.0)
      frame = a

      site = [rid(1), rid(2), rid(3)]
      analysis = analyze_backbone_mobility([a, b], site, [rid(2)], frame)
      mob = analysis.residues.find! { |m| m.resid == rid(2) }
      mob.mobile.should be_false
    end
  end
end
