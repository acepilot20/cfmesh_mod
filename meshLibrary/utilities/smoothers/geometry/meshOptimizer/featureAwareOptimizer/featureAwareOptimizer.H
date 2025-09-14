class featureAwareOptimizer : public meshOptimizer
{
public:
    featureAwareOptimizer(polyMeshGen& mesh);
    
    // Feature constraint interface
    void constrainFeatures(const edgeList& featureEdges);
    void constrainFeatureCells(const labelList& featureCells);
    
    // Enhanced optimization methods
    void optimizeWithFeatureConstraints();
    void optimizeFeatureBoundaryLayer();
    
    // Configuration
    void setFeatureDeviationLimit(scalar maxDeviation);
    void setFeatureSmoothingFactor(scalar factor);

protected:
    // Override base class methods with feature awareness
    virtual void applyVertexMotionConstraints();
    virtual void calculateFeatureAwareVertexMovement();
    
    // Feature preservation methods
    void enforceFeatureAlignment();
    void preserveFeatureGeometry();
    void smoothFeatureTransitions();

private:
    // Feature data
    edgeList featureEdges_;
    labelList featureCells_;
    scalar maxFeatureDeviation_;
    scalar featureSmoothingFactor_;
    
    // Constraint management
    void setupFeatureConstraints();
    void updateFeatureConstraints();
    void verifyFeatureConstraints();
};