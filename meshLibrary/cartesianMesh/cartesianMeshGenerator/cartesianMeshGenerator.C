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
				featureImportanceLevels_(),
		maxFeatureLevels_(3)
	{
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
		featureDirections_(),
		curvatureThreshold_(0.1),
				minAlignment_(0.7),
				minImportance_(0.4),
				maxDistanceFactor_(0.5),
		featureImportanceLevels_()
	{
	{
	{
		if (true)
		{
			checkMeshDict cmd(meshDict_);
		}

		// Check if feature refinement is enabled
		if (meshDict_.found("featureRefinement"))
		{
			const dictionary& featureDict = meshDict_.subDict("featureRefinement");
			enableFeatureRefinement_ = readBool(featureDict.lookup("enabled"));
			featureDict.readIfPresent("curvatureThreshold", curvatureThreshold_);
			featureDict.readIfPresent("minAlignment", minAlignment_);
			featureDict.readIfPresent("minImportance", minImportance_);
			featureDict.readIfPresent("maxDistanceFactor", maxDistanceFactor_);
			featureDict.readIfPresent("maxFeatureLevels", maxFeatureLevels_);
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
    labelList protectedCells;
    if (!enableFeatureRefinement_)
    {
        return protectedCells;
    }

    intersectionAnalyzer analyzer(mesh_, *octreePtr_);

    // Thresholds to be read from meshDict, with defaults
    scalar alignmentThreshold = 0.8; // Placeholder
    scalar importanceThreshold = 0.5; // Placeholder

    // 1. Iterate through all cells
    for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
    {
        const polyCell& cell = mesh_.cells()[cellI];
        const boundingBox cellBox(mesh_.points(), cell.points(mesh_.faces()));

        bool cellAdded = false;

        // 2. Iterate through all features (edges)
        for (label edgeI = 0; edgeI < featureEdges_.size(); ++edgeI)
        {
            if (cellAdded) break;

            const edge& e = featureEdges_[edgeI];
            const point& p1 = mesh_.points()[e.start()];
            const point& p2 = mesh_.points()[e.end()];

            if (cellBox.intersects(p1) || cellBox.intersects(p2) || cellBox.intersects(edge(p1, p2).bbox()))
            {
                intersectionGeometry intersection = analyzer.analyzeCellIntersections(cellI);

                bool passesCriteria = false;

                // Curvature criterion
                if (featureCurvatures_[edgeI] > curvatureThreshold_)
                {
                    passesCriteria = true;
                }

                // Alignment criterion
                if (!passesCriteria && intersection.alignmentQuality > alignmentThreshold)
                {
                    passesCriteria = true;
                }

                // Prioritization criterion (placeholder)
                // Assuming featureImportanceLevels_ is available and populated.
                // if (passesCriteria && featureImportanceLevels_[edgeI] > importanceThreshold)
                if (passesCriteria) // Placeholder logic
                {
                    protectedCells.append(cellI);
                    cellAdded = true;
                }
            }
        }
    }

    return protectedCells;
}

	// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //entify feature-aligned cells
		return protectedCells;
	}

	// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //*********************************************************************** //* * //

} // End namespace Foam

// ************************************************************************* //*********************************************************************** //**************************************************** //