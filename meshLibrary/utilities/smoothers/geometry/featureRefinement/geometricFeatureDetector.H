class geometricFeatureDetector
{
public:
    // Constructor
    geometricFeatureDetector(const triSurf& surface);
    
    // Configuration
    void readSettings(const dictionary& dict);
    
    // Feature detection methods
    void detectSharpEdges();
    void detectHighCurvatureRegions();
    void classifyFeatureImportance();
    
    // Access results
    const edgeList& featureEdges() const;
    const scalarField& featureCurvatures() const;
    const vectorField& featureDirections() const;
    const labelList& featureImportanceLevels() const;
    
    // Advanced detection methods
    void performWaveletAnalysis();
    void detectMultiScaleFeatures();
    void calculateFeatureSaliency();

private:
    // Core detection algorithms
    void calculateEdgeDihedralAngles();
    void computeSurfaceCurvature();
    void clusterSimilarFeatures();
    void calculateFeatureConsistency();
    
    // Data members
    const triSurf& surface_;
    edgeList featureEdges_;
    scalarField featureCurvatures_;
    vectorField featureDirections_;
    labelList featureImportanceLevels_;
    
    // Configuration parameters
    scalar minFeatureAngle_;
    scalar curvatureThreshold_;
    bool useWaveletAnalysis_;
    label maxFeatureLevels_;
};