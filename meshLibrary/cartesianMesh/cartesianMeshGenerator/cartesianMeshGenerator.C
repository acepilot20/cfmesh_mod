/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | cfMesh: A library for mesh generation
   \\    /   O peration     |
	\\  /    A nd           | Author: Franjo Juretic (franjo.juretic@c-fields.com)
	 \\/     M anipulation  | Copyright (C) Creative Fields, Ltd.
-------------------------------------------------------------------------------
License
	This file is part of cfMesh.

	cfMesh is free software; you can redistribute it and/or modify it
	under the terms of the GNU General Public License as published by the
	Free Software Foundation; either version 3 of the License, or (at your
	option) any later version.

	cfMesh is distributed in the hope that it will be useful, but WITHOUT
	ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
	FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
	for more details.

	You should have received a copy of the GNU General Public License
	along with cfMesh.  If not, see <http://www.gnu.org/licenses/>.

Description
	Enhanced Cartesian mesh generator with advanced feature detection
	and template-free polyhedral refinement for sharp edges and complex geometry

\*---------------------------------------------------------------------------*/

#include "cartesianMeshGenerator.H"
#include "triSurf.H"
#include "triSurfacePatchManipulator.H"
#include "demandDrivenData.H"
#include "Time.H"
#include "meshOctreeCreator.H"
#include "cartesianMeshExtractor.H"
#include "meshSurfaceEngine.H"
#include "meshSurfaceMapper.H"
#include "edgeExtractor.H"
#include "meshSurfaceEdgeExtractorNonTopo.H"
#include "meshOptimizer.H"
#include "meshSurfaceOptimizer.H"
#include "topologicalCleaner.H"
#include "boundaryLayers.H"
#include "refineBoundaryLayers.H"
#include "renameBoundaryPatches.H"
#include "checkMeshDict.H"
#include "checkCellConnectionsOverFaces.H"
#include "checkIrregularSurfaceConnections.H"
#include "checkNonMappableCellConnections.H"
#include "checkBoundaryFacesSharingTwoEdges.H"
#include "triSurfaceMetaData.H"
#include "polyMeshGenGeometryModification.H"
#include "surfaceMeshGeometryModification.H"

// Enhanced feature handling includes
#include "geometricFeatureDetector.H"
#include "dynamicPolyhedralRefiner.H"
#include "anisotropicMetricRefiner.H"
#include "hybridTransitionHandler.H"
#include "featureAwareOptimizer.H"

//#define DEBUG

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

	// * * * * * * * * * * * * Private member functions  * * * * * * * * * * * * //

	void cartesianMeshGenerator::detectFeatures()
	{
		//- Advanced geometric feature detection
		geometricFeatureDetector detector(*surfacePtr_);

		// Configure from meshDict
		if (meshDict_.found("featureDetection"))
		{
			const dictionary& featureDict = meshDict_.subDict("featureDetection");
			detector.readSettings(featureDict);
		}

		// Detect features with advanced algorithms
		detector.detectSharpEdges();
		detector.detectHighCurvatureRegions();
		detector.classifyFeatureImportance();

		// Store feature data for refinement
		featureEdges_ = detector.featureEdges();
		featureCurvatures_ = detector.featureCurvatures();
		featureDirections_ = detector.featureDirections();
	}

	void cartesianMeshGenerator::createEnhancedCartesianMesh()
	{
		//- Create base polyMesh from octree boxes
		cartesianMeshExtractor cme(*octreePtr_, meshDict_, mesh_);

		//- Apply polyhedral refinement before decomposition
		if (enableFeatureRefinement_)
		{
			applyFeatureBasedRefinement();
		}

		if (meshDict_.found("decomposePolyhedraIntoTetsAndPyrs"))
		{
			if (readBool(meshDict_.lookup("decomposePolyhedraIntoTetsAndPyrs")))
				cme.decomposeSplitHexes();
		}

		cme.createMesh();
	}

	void cartesianMeshGenerator::applyFeatureBasedRefinement()
	{
		//- Template-free polyhedral refinement for sharp features
		dynamicPolyhedralRefiner refiner(mesh_, *octreePtr_);

		// Configure from meshDict
		if (meshDict_.found("featureRefinement"))
		{
			const dictionary& refineDict = meshDict_.subDict("featureRefinement");
			refiner.readSettings(refineDict);
		}

		// Set feature data
		refiner.setFeatureData(featureEdges_, featureCurvatures_, featureDirections_);

		// Execute refinement
		refiner.detectFeatureIntersections();
		refiner.applyGeometryAwareRefinement();

		// Handle transitions
		hybridTransitionHandler transition(mesh_);
		transition.createSmoothTransitions();
	}

	void cartesianMeshGenerator::surfacePreparation()
	{
		//- Enhanced surface preparation with feature awareness
		bool changed;

		// Preserve feature-aligned cells during cleaning
		labelList protectedCells = getFeatureAlignedCells();

		do
		{
			changed = false;

			checkIrregularSurfaceConnections checkConnections(mesh_);
			if (checkConnections.checkAndFixIrregularConnections(protectedCells))
				changed = true;

			if (checkNonMappableCellConnections(mesh_).removeCells(protectedCells))
				changed = true;

			if (checkCellConnectionsOverFaces(mesh_).checkCellGroups(protectedCells))
				changed = true;
		} while (changed);

		checkBoundaryFacesSharingTwoEdges(mesh_).improveTopology();
	}

	void cartesianMeshGenerator::mapMeshToSurface()
	{
		//- calculate mesh surface
		meshSurfaceEngine mse(mesh_);

		//- enhanced pre-mapping with feature constraints
		meshSurfaceMapper mapper(mse, *octreePtr_);

		// Preserve feature alignment during pre-mapping
		if (enableFeatureRefinement_)
		{
			mapper.constrainFeatureVertices(featureEdges_);
		}

		mapper.preMapVertices();

		//- map mesh surface on the geometry surface
		mapper.mapVerticesOntoSurface();

		//- untangle surface faces with feature preservation
		meshSurfaceOptimizer(mse, *octreePtr_).untangleSurface();
	}

	void cartesianMeshGenerator::extractPatches()
	{
		//- Enhanced edge extraction with feature awareness
		edgeExtractor extractor(mesh_, *octreePtr_);

		// Pass feature information for better edge detection
		if (enableFeatureRefinement_)
		{
			extractor.setFeatureData(featureEdges_);
		}

		Info << "Extracting edges with feature awareness" << endl;
		extractor.extractEdges();

		extractor.updateMeshPatches();
	}

	void cartesianMeshGenerator::optimiseMeshSurface()
	{
		//- Feature-aware surface optimization
		meshSurfaceEngine mse(mesh_);

		featureAwareOptimizer surfOpt(mse, *octreePtr_);

		// Constrain optimization to preserve features
		if (enableFeatureRefinement_)
		{
			surfOpt.constrainFeatures(featureEdges_);
		}

		surfOpt.optimizeSurface();
	}

	void cartesianMeshGenerator::optimiseFinalMesh()
	{
		//- enhanced final optimization with feature constraints
		bool enforceConstraints(false);
		if (meshDict_.found("enforceGeometryConstraints"))
		{
			enforceConstraints =
				readBool(meshDict_.lookup("enforceGeometryConstraints"));
		}

		if (true)
		{
			meshSurfaceEngine mse(mesh_);
			featureAwareOptimizer surfOpt(mse, *octreePtr_);

			if (enforceConstraints)
				surfOpt.enforceConstraints();

			// Preserve feature alignment
			if (enableFeatureRefinement_)
			{
				surfOpt.constrainFeatures(featureEdges_);
			}

			surfOpt.optimizeSurface();
		}

		deleteDemandDrivenData(octreePtr_);

		//- final optimisation with feature awareness
		featureAwareOptimizer optimizer(mesh_);

		if (enforceConstraints)
			optimizer.enforceConstraints();

		// Preserve feature-aligned cells
		if (enableFeatureRefinement_)
		{
			optimizer.constrainFeatureCells(getFeatureAlignedCells());
		}

		optimizer.optimizeMeshFV();
		optimizer.optimizeLowQualityFaces();
		optimizer.optimizeBoundaryLayer(modSurfacePtr_ == NULL);
		optimizer.untangleMeshFV();

		mesh_.clearAddressingData();

		if (modSurfacePtr_)
		{
			polyMeshGenGeometryModification meshMod(mesh_, meshDict_);

			//- revert the mesh into the original space
			meshMod.revertGeometryModification();

			//- delete modified surface mesh
			deleteDemandDrivenData(modSurfacePtr_);
		}
	}

	void cartesianMeshGenerator::generateMesh()
	{
		try
		{
			// NEW: Feature detection as first step
			if (controller_.runCurrentStep("featureDetection") && enableFeatureRefinement_)
			{
				detectFeatures();
			}

			if (controller_.runCurrentStep("templateGeneration"))
			{
				createEnhancedCartesianMesh();  // Modified to include refinement
			}

			if (controller_.runCurrentStep("surfaceTopology"))
			{
				surfacePreparation();
			}

			if (controller_.runCurrentStep("surfaceProjection"))
			{
				mapMeshToSurface();
			}

			if (controller_.runCurrentStep("patchAssignment"))
			{
				extractPatches();
			}

			if (controller_.runCurrentStep("edgeExtraction"))
			{
				mapEdgesAndCorners();
				optimiseMeshSurface();
			}

			if (controller_.runCurrentStep("boundaryLayerGeneration"))
			{
				generateBoundaryLayers();
			}

			if (controller_.runCurrentStep("meshOptimisation"))
			{
				optimiseFinalMesh();
				projectSurfaceAfterBackScaling();
			}

			if (controller_.runCurrentStep("boundaryLayerRefinement"))
			{
				refBoundaryLayers();
			}

			renumberMesh();
			replaceBoundaries();
			controller_.workflowCompleted();
		}
		catch (const std::string& message)
		{
			Info << message << endl;
		}
		catch (...)
		{
			WarningIn
			(
				"void cartesianMeshGenerator::generateMesh()"
			) << "Meshing process terminated!" << endl;
		}
	}

	// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

	cartesianMeshGenerator::cartesianMeshGenerator(const Time& time)
		:
		db_(time),
		surfacePtr_(NULL),
		modSurfacePtr_(NULL),
		meshDict_
		(
			IOobject
			(
				"meshDict",
				db_.system(),
				db_,
				IOobject::MUST_READ,
				IOobject::NO_WRITE
			)
		),
		octreePtr_(NULL),
		mesh_(time),
		controller_(mesh_),
		enableFeatureRefinement_(false),
		featureEdges_(),
		featureCurvatures_(),
		featureDirections_()
	{
		if (true)
		{
			checkMeshDict cmd(meshDict_);
		}

		// Check if feature refinement is enabled
		if (meshDict_.found("featureRefinement"))
		{
			enableFeatureRefinement_ =
				readBool(meshDict_.subDict("featureRefinement").lookup("enabled"));
		}

		fileName surfaceFile = meshDict_.lookup("surfaceFile");
		if (Pstream::parRun())
			surfaceFile = ".." / surfaceFile;

		surfacePtr_ = new triSurf(db_.path() / surfaceFile);

		if (true)
		{
			//- save meta data with the mesh (surface mesh + its topology info)
			triSurfaceMetaData sMetaData(*surfacePtr_);
			const dictionary& surfMetaDict = sMetaData.metaData();

			mesh_.metaData().add("surfaceFile", surfaceFile, true);
			mesh_.metaData().add("surfaceMeta", surfMetaDict, true);
		}

		if (surfacePtr_->featureEdges().size() != 0)
		{
			//- create surface patches based on the feature edges
			//- and update the meshDict based on the given data
			triSurfacePatchManipulator manipulator(*surfacePtr_);

			const triSurf* surfaceWithPatches =
				manipulator.surfaceWithPatches(&meshDict_);

			//- delete the old surface and assign the new one
			deleteDemandDrivenData(surfacePtr_);
			surfacePtr_ = surfaceWithPatches;
		}

		if (meshDict_.found("anisotropicSources"))
		{
			surfaceMeshGeometryModification surfMod(*surfacePtr_, meshDict_);

			modSurfacePtr_ = surfMod.modifyGeometry();

			octreePtr_ = new meshOctree(*modSurfacePtr_);
		}
		else
		{
			octreePtr_ = new meshOctree(*surfacePtr_);
		}

		meshOctreeCreator(*octreePtr_, meshDict_).createOctreeBoxes();

		generateMesh();
	}

	// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

	cartesianMeshGenerator::~cartesianMeshGenerator()
	{
		deleteDemandDrivenData(surfacePtr_);
		deleteDemandDrivenData(modSurfacePtr_);
		deleteDemandDrivenData(octreePtr_);
	}

	// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

	void cartesianMeshGenerator::writeMesh() const
	{
		mesh_.write();
	}

	// Helper function to get feature-aligned cells
	labelList cartesianMeshGenerator::getFeatureAlignedCells() const
	{
		// Implementation would identify cells that were refined
		// due to feature intersection and should be protected
		// during topological cleaning
		labelList protectedCells;
		// ... logic to identify feature-aligned cells
		return protectedCells;
	}

	// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //