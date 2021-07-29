### This is a detailed description of how the PCTSEA analysis is implemented in Java.  
  
This guide is supposed to help future developers to continue improving this software.  

### Flow chart:   
See a flow chart [here](https://github.com/proteomicsyates/pctsea-parent/raw/main/docs/flow_chart.png)

Both command line and web versions are coupled to the pctsea-core module where the ***PCTSEA.java*** class is defined and where the logic of the analysis is implemented, more in particular, in the ***run()*** method which has been filled with comments so that can be followed.

This class is well documented, with a lot of comments along the code, however here there is more information about it that might be useful:  

In order to change scoring methods, the developer should focus on method
```java
private int calculateScoresToRankSingleCells(
   List<SingleCell> singleCellList,
   GeneExpressionsRetriever interactorExpressions, 
   ScoringSchema scoringSchema, 
   boolean writeScoresFile,
   boolean outputToLog, 
   boolean getExpressionsUsedForScore, 
   boolean takeZerosForCorrelation,
   double minCorrelation) throws IOException
```
where depending on the *ScoringMethod* of the *ScoringSchema* a different score is calculated per *SingleCell* that reorder them in a ranking list used in the Kolmogorov-Smirnov test used for the calculation of the enrichment score.  

Inside this method there is a *switch* clause that calls the appropriate method depending on the *ScoringMethod*:
```java
switch (scoringMethod) {
   case PEARSONS_CORRELATION:
      singleCell.calculateCorrelation(interactorExpressions, getExpressionsUsedForScore, minCorrelation);
      break;
   case SIMPLE_SCORE:
      singleCell.calculateSimpleScore(interactorExpressions, getExpressionsUsedForScore, minCorrelation);
      break;
   case DOT_PRODUCT:
      singleCell.calculateDotProductScore(interactorExpressions, takeZerosForCorrelation, getExpressionsUsedForScore); 
      break;
   case REGRESSION:
      singleCell.calculateRegressionCoefficient(interactorExpressions, getExpressionsUsedForScore);
      break;
   default:
      throw new IllegalArgumentException("Method " + scoringMethod.getScoreName() + " still not supported.");
}
```
As you can note, the implementation of the scores is actually performed inside of each singleCell object.  

Once all single cells have a score of similarityagainst the input protein list, we used the ranked list of single cells in a Kolmogorov-Smirnov test, following indications similar to [Gene Set Enrichment Analysis](https://www.pathwaycommons.org/guide/primers/data_analysis/gsea/).
