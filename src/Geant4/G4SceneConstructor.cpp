#include "Geant4/G4SceneConstructor.hpp"
#include "Geometry.hpp"
#include "RadiationSource.hpp"
#include "CArm.hpp"
#include <G4NistManager.hh>
#include <G4ThreeVector.hh>
#include <G4PVPlacement.hh>
#include <G4Box.hh>
#include <G4LogicalVolume.hh>
#include "Geant4/G4World.hpp"
#include "Geant4/G4RadiationFieldDetector.hpp"
#include <algorithm>
#include <stdexcept>
#include <functional>
#include <glm/glm.hpp>
#include "G4Tubs.hh"


using namespace RadiationSimulation;
using namespace RadiationSimulation::Geometry;
using namespace RadiationSimulation::Geant4;


G4NistManager* MaterialSolver::nist_man = NULL;

void RadiationSimulation::Geant4::SceneConstructor::place_mesh(std::shared_ptr<Geant4::Mesh> mesh, G4LogicalVolume* parent)
{
	auto m_name = mesh->getMesh()->getMaterialName();
	if (m_name.size() > 0)
		mesh->setMaterial(MaterialSolver::get_material(m_name));
	else
		mesh->setMaterial(this->world_material);
	mesh->place(parent);

	for (auto& child : mesh->getChildren()) {
		this->place_mesh(child, mesh->getVolume().get());
	}
}

std::vector<const G4Material*> Geant4::SceneConstructor::patient_materials() const
{
	std::vector<const G4Material*> patient, other = { this->world_material };
	std::function<void(const std::shared_ptr<Geant4::Mesh>&)> sort = [&](const std::shared_ptr<Geant4::Mesh>& gm) {
		if (gm->getMesh()->isPatient()) {
			for (const G4Material* material : gm->getMaterials())
				if (std::find(patient.begin(), patient.end(), material) == patient.end())
					patient.push_back(material);
			return;
		}
		other.push_back(gm->getVolume()->GetMaterial());
		for (const auto& child : gm->getChildren())
			sort(child);
	};
	for (const auto& gm : this->g4meshes)
		sort(gm);
	// the detector tells the patient apart by material: one shared with other geometry or the world would stop scoring there too
	for (const G4Material* material : patient)
		if (std::find(other.begin(), other.end(), material) != other.end())
			throw std::runtime_error("Material " + material->GetName() + " is used by the patient and by other geometry or the world. "
				"Nothing is scored inside the patient's materials, so they must not be used anywhere else.");
	return patient;
}

Geant4::SceneConstructor::SceneConstructor(const std::vector<std::shared_ptr<Geometry::Mesh>>& meshes)
	: G4VUserDetectorConstruction()
{
	this->world_dim = G4ThreeVector(0, 0, 0);
	for (auto& m : meshes) {
		// NON-OWNING: Geant4::Mesh is a G4TessellatedSolid, owned by G4SolidStore — see the note in ::Construct.
		this->g4meshes.push_back(
			std::shared_ptr<Geant4::Mesh>(new Geant4::Mesh(m, length_unit_in_meshes), [](Geant4::Mesh*) {})
		);
	}

	RadiationSimulation::World::Get()->set_geometries(meshes);
}

G4VPhysicalVolume* Geant4::SceneConstructor::Construct()
{
	//auto world_info = RadiationSimulation::World::get_world_info();

	// Size the world so it at least matches the configured field (RadiationSimulation::World::dimensions) but grows to enclose
	// the geometry and the source when either exceeds it: the geometry may be larger than the scored field
	// and the source can sit outside it, yet every primary vertex and all geometry must lie inside the
	// world. A snug fit also avoids tracking through an oversized air volume.
	this->world_dim = G4ThreeVector(RadiationSimulation::World::get_world_info()->dimensions.x * m, RadiationSimulation::World::get_world_info()->dimensions.y * m, RadiationSimulation::World::get_world_info()->dimensions.z * m);

	// Start from the configured field size (WorldDim is the full extent, so its half is the floor). The
	// geometry and source reaches carry a small margin so neither sits exactly on the world boundary, but
	// the floor itself is not inflated: when nothing exceeds WorldDim, the world equals WorldDim.
	glm::vec3 half_extent = glm::vec3(this->world_dim.x(), this->world_dim.y(), this->world_dim.z()) / 2.f;

	// meshes that move with the C-arm (image detector, tube, arm) are turned to the pose of this run's tube first
	const auto source = RadiationSimulation::World::Get()->get_radiation_source();
	for (const auto& gm : this->g4meshes) {
		const auto& mesh = gm->getMesh();
		if (!mesh->turnsWithCArm())
			continue;
		if (source == nullptr)
			throw std::runtime_error("Mesh \"" + mesh->getName() + "\" of Type \"" + mesh->getType() + "\" moves with the X-ray tube, but no radiation source is set.");
		const glm::vec3 focal_spot = source->getLocation() * static_cast<float>(m);
		if (mesh->isImageDetector() && mesh->getIsocenterDistanceRange().has_value()) {
			if (source->getShape() == nullptr)
				throw std::runtime_error("Image detector \"" + mesh->getName() + "\" is fitted to the beam, but the radiation source has no shape.");
			const glm::vec2 range = mesh->getIsocenterDistanceRange().value();
			const double distance = gm->fitToBeam(glm::length(focal_spot), source->getShape()->getHalfTangents(), range.x * m, range.y * m);
			G4cout << "Image detector \"" << mesh->getName() << "\": entrance face " << distance / m << " m from the isocentre" << G4endl;
		}
		gm->turnWithCArm(mesh->isCArm() ? source->getCArmStructureRotation() : source->getCArmRotation(), mesh->isXRayTube() ? G4ThreeVector(focal_spot.x, focal_spot.y, focal_spot.z) : G4ThreeVector());
	}

	const float margin = 1.05f;
	std::function<void(const std::shared_ptr<Geant4::Mesh>&, const glm::vec3&)> grow_to_mesh =
		[&](const std::shared_ptr<Geant4::Mesh>& gm, const glm::vec3& parent_pos) {
			const glm::vec3 pos = parent_pos + gm->getMesh()->getPosition();   // world position, G4 units
			const auto& bb = gm->getBoundingBox();                             // local AABB, G4 units
			half_extent = glm::max(half_extent, margin * glm::abs(pos + bb.first));
			half_extent = glm::max(half_extent, margin * glm::abs(pos + bb.second));
			for (const auto& child : gm->getChildren())
				grow_to_mesh(child, pos);
		};
	for (const auto& gm : this->g4meshes) {
		if (gm->getMesh()->turnsWithCArm()) {
			// turned placements: grow to where the rotated box really lies
			for (const G4ThreeVector& c : gm->placedBoundingBoxCorners())
				half_extent = glm::max(half_extent, margin * glm::abs(glm::vec3(c.x(), c.y(), c.z())));
			continue;
		}
		grow_to_mesh(gm, glm::vec3(0.f));
	}

	if (RadiationSimulation::World::Get()->get_radiation_source() != nullptr) {
		const glm::vec3 source_pos = RadiationSimulation::World::Get()->get_radiation_source()->getLocation() * static_cast<float>(m);
		half_extent = glm::max(half_extent, margin * glm::abs(source_pos));
	}

	this->max_world_extend = half_extent * 2.f;

	G4cout << "World volume full extent: "
	       << max_world_extend.x / m << " x " << max_world_extend.y / m << " x " << max_world_extend.z / m
	       << " m (recorded field: "
	       << world_dim.x() / m << " x " << world_dim.y() / m << " x " << world_dim.z() / m << " m)" << G4endl;

	G4Box* worldBox = new G4Box("World", this->max_world_extend.x / 2.0, this->max_world_extend.y / 2.0, this->max_world_extend.z / 2.0);
	this->world_material = MaterialSolver::get_material(RadiationSimulation::World::get_world_info()->material);
	if (this->world_material == NULL)
		throw std::runtime_error("World Material could not be loaded!");

	G4LogicalVolume* worldLog = new G4LogicalVolume(worldBox, world_material, "World");
	// Geometry is placed directly in the (large) world, not in a box the size of the scored field. Flux is
	// scored per step from the voxel position (bounds-checked in the detector), so the recorded field
	// (RadiationSimulation::World::dimensions) may be SMALLER than the geometry: the mesh simply extends beyond the field into
	// the surrounding world. A physical tracker box the size of the field would instead force the field to
	// enclose the whole mesh (the mesh would otherwise protrude its mother volume).
	G4VPhysicalVolume* worldPhys = new G4PVPlacement(
		0,
		G4ThreeVector(0, 0, 0),
		worldLog,
		"World",
		nullptr,
		false,
		0
	);

	// Geant4's stores own all geometry (G4SolidStore / G4LogicalVolumeStore / the material table delete these
	// at teardown). Hold them as NON-OWNING shared_ptr (no-op deleter) so only Geant4 deletes them.
	Geant4::World::initialize(
		std::shared_ptr<G4Box>(worldBox, [](G4Box*) {}),
		std::shared_ptr<G4Material>(world_material, [](G4Material*) {}),
		std::shared_ptr<G4LogicalVolume>(worldLog, [](G4LogicalVolume*) {})
	);

	for (auto& m : g4meshes) {
		this->place_mesh(m, worldLog);
	}
	// checked once everything is placed, so the arm is tested against all other volumes
	for (const auto& m : g4meshes) {
		if (m->getMesh()->isCArm() && m->overlapsAfterPlacement(20000))
			throw RadiationSimulation::Geometry::CArm::PoseCollision("The C-arm \"" + m->getMesh()->getName() + "\" collides with other geometry in this pose.");
	}

	if (RadiationSimulation::World::Get()->get_radiation_field_detector()) {
		RadiationSimulation::World::Get()->get_radiation_field_detector()->SetUp(this->patient_materials());
	}

	return worldPhys;
}

void Geant4::SceneConstructor::ConstructSDandField()
{
	
}

std::map<G4String, G4Material*> RadiationSimulation::Geant4::MaterialSolver::custom_materials;

void RadiationSimulation::Geant4::MaterialSolver::init_custom_materials()
{
	G4Element* H = MaterialSolver::nist_man->FindOrBuildElement("H");
	G4Element* C = MaterialSolver::nist_man->FindOrBuildElement("C");
	G4Element* N = MaterialSolver::nist_man->FindOrBuildElement("N");
	G4Element* O = MaterialSolver::nist_man->FindOrBuildElement("O");
	G4Element* P = MaterialSolver::nist_man->FindOrBuildElement("P");
	G4Element* Ca = MaterialSolver::nist_man->FindOrBuildElement("Ca");
	G4Element* Mg = MaterialSolver::nist_man->FindOrBuildElement("Mg");
	G4Element* Na = MaterialSolver::nist_man->FindOrBuildElement("Na");
	G4Element* K = MaterialSolver::nist_man->FindOrBuildElement("K");
	G4Element* S = MaterialSolver::nist_man->FindOrBuildElement("S");
	G4Element* Cl = MaterialSolver::nist_man->FindOrBuildElement("Cl");
	G4Element* Fe = MaterialSolver::nist_man->FindOrBuildElement("Fe");
	G4Element* Cs = MaterialSolver::nist_man->FindOrBuildElement("Cs");
	G4Element* I = MaterialSolver::nist_man->FindOrBuildElement("I");

	G4Material* Polyamide = new G4Material("Polyamide", 1.14 * g / cm3, 4);
	Polyamide->AddElement(H, 11);
	Polyamide->AddElement(C, 6);
	Polyamide->AddElement(N, 1);
	Polyamide->AddElement(O, 1);

	MaterialSolver::custom_materials["Polyamide"] = Polyamide;

	auto nist = G4NistManager::Instance();
	auto carbonFiber = nist->FindMaterial("G4_CARBON_FIBER");
	if (carbonFiber == nullptr) {
		carbonFiber = G4Material::GetMaterial("G4_CARBON_FIBER", false);

		if (carbonFiber == nullptr) {
			G4cout << "Creating CarbonFiber material as it is not present in this Geant4 version" << G4endl;
			carbonFiber = new G4Material("CarbonFiber", 1.60 * g / cm3, 2);
			G4Material* GraphiteCarbon = new G4Material("GraphiteCarbon", 1.80 * g / cm3, 1);
			GraphiteCarbon->AddElement(C, 1.0);
			G4Material* Epoxy = new G4Material("Epoxy", 1.20 * g / cm3, 3);
			Epoxy->AddElement(C, 0.60);
			Epoxy->AddElement(H, 0.08);
			Epoxy->AddElement(O, 0.32);
			carbonFiber->AddMaterial(GraphiteCarbon, 0.60);
			carbonFiber->AddMaterial(Epoxy, 0.40);
		}
	}
	MaterialSolver::custom_materials["CarbonFiber"] = carbonFiber;


	// Aproximate composition from ICRU Report 46, ICRP Publ. 110
	// from: https://gitlab.cern.ch/geant4/geant4/-/blob/master/examples/advanced/ICRP110_HumanPhantoms/src/ICRP110PhantomMaterial_Male.cc
	G4cout << "Creating Spongiosa material as it is not present in this Geant4 version" << G4endl;
	auto spongiosa = new G4Material("ThoraticSpongiosa", 1.074 * g / cm3, 11);
	spongiosa->AddElement(H, 0.099);
	spongiosa->AddElement(C, 0.376);
	spongiosa->AddElement(N, 0.027);
	spongiosa->AddElement(O, 0.459);
	spongiosa->AddElement(Na, 0.001);
	spongiosa->AddElement(P, 0.012);
	spongiosa->AddElement(S, 0.002);
	spongiosa->AddElement(Cl, 0.002);
	spongiosa->AddElement(K, 0.001);
	spongiosa->AddElement(Ca, 0.020);
	spongiosa->AddElement(Fe, 0.001);
	MaterialSolver::custom_materials["ThoraticSpongiosa"] = spongiosa;

	// From https://apc.u-paris.fr/~franco/g4doxy4.10/html/class_materials.html
	G4Material* CsI = new G4Material("CsI", 4.51 * g / cm3, 2);
	CsI->AddElement(Cs, 0.5);
	CsI->AddElement(I, 0.5);
	MaterialSolver::custom_materials["CsI"] = CsI;

	G4Material* PU_foam = new G4Material("PU_foam", 0.05 * g / cm3, 4);
	PU_foam->AddElement(C, 0.48);
	PU_foam->AddElement(H, 0.36);
	PU_foam->AddElement(O, 0.10);
	PU_foam->AddElement(N, 0.06);
	MaterialSolver::custom_materials["PU_foam"] = PU_foam;

	// C-arm structure smeared over a solid mesh: a hollow aluminium box section (~10 x 20 cm, 5 mm walls, ~15 % of
	// the cross section) under ~3 mm polycarbonate covers, i.e. ~0.40 g/cm3 Al and ~0.11 g/cm3 polymer.
	G4Material* CArm_AlPolymer = new G4Material("CArm_AlPolymer", 0.51 * g / cm3, 2);
	CArm_AlPolymer->AddMaterial(nist->FindOrBuildMaterial("G4_Al"), 0.78);
	CArm_AlPolymer->AddMaterial(nist->FindOrBuildMaterial("G4_POLYCARBONATE"), 0.22);
	MaterialSolver::custom_materials["CArm_AlPolymer"] = CArm_AlPolymer;
	// the same aluminium (0.40 g/cm3 smeared) with more polymer cover and filling
	G4Material* CArm_AlPolymer_PC45 = new G4Material("CArm_AlPolymer_PC45", 0.85 * g / cm3, 2);
	CArm_AlPolymer_PC45->AddMaterial(nist->FindOrBuildMaterial("G4_Al"), 0.40 / 0.85);
	CArm_AlPolymer_PC45->AddMaterial(nist->FindOrBuildMaterial("G4_POLYCARBONATE"), 0.45 / 0.85);
	MaterialSolver::custom_materials["CArm_AlPolymer_PC45"] = CArm_AlPolymer_PC45;
	G4Material* CArm_AlPolymer_PC100 = new G4Material("CArm_AlPolymer_PC100", 1.40 * g / cm3, 2);
	CArm_AlPolymer_PC100->AddMaterial(nist->FindOrBuildMaterial("G4_Al"), 0.40 / 1.40);
	CArm_AlPolymer_PC100->AddMaterial(nist->FindOrBuildMaterial("G4_POLYCARBONATE"), 1.00 / 1.40);
	MaterialSolver::custom_materials["CArm_AlPolymer_PC100"] = CArm_AlPolymer_PC100;
}

G4Material* MaterialSolver::get_material(const G4String& name)
{
	G4String material_name = name;
	G4StrUtil::to_upper(material_name);   // G4String::toUpper() is deprecated
	if (material_name.substr(0, 2) != "G4") {
		material_name = G4String("G4_") + material_name;
	}
	G4Material* mat = nullptr;
	try {
		mat = MaterialSolver::get_nist_man()->FindOrBuildMaterial(material_name);
	}
	catch (std::runtime_error&) {
	}
	if (mat == nullptr) {
		try {
			mat = MaterialSolver::get_nist_man()->FindOrBuildMaterial(name);
		}
		catch (std::runtime_error&) {
		}
	}
	if (mat == nullptr) {
		mat = G4Material::GetMaterial(material_name, false);
	}
	if (mat == nullptr) {
		mat = G4Material::GetMaterial(name, false);
	}

	if (mat == nullptr) {
		auto found = MaterialSolver::custom_materials.find(name);
		if (found == MaterialSolver::custom_materials.end())
			throw std::runtime_error("Material '" + name + "' could not be found!");
		mat = found->second;
	}
	return mat;
}

G4NistManager* MaterialSolver::get_nist_man()
{
	if (MaterialSolver::nist_man == NULL) {
		MaterialSolver::nist_man = G4NistManager::Instance();
		MaterialSolver::init_custom_materials();
	}
	return MaterialSolver::nist_man;
}
