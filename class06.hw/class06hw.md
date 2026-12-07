# Class 06 Homework
Joselyne Rangel (A17319396)

- [Section 1: Improving analysis code by writing
  functions](#section-1-improving-analysis-code-by-writing-functions)
- [Part A: Improving the code](#part-a-improving-the-code)
- [Part B: Protein Analysis](#part-b-protein-analysis)
- [Q1. What type of object is returned from the read.pdb()
  function?](#q1-what-type-of-object-is-returned-from-the-readpdb-function)
- [Q2. What does the `trim.pdb()` function
  do?](#q2-what-does-the-trimpdb-function-do)
- [Q3. What input parameter would turn off the marginal black and grey
  rectangles in the plots and what do they represent in this
  case?](#q3-what-input-parameter-would-turn-off-the-marginal-black-and-grey-rectangles-in-the-plots-and-what-do-they-represent-in-this-case)
- [Q4. What would be a better plot to compare across the different
  proteins?](#q4-what-would-be-a-better-plot-to-compare-across-the-different-proteins)
- [Q5. Which proteins are more similar to each other in their B-factor
  trends. How could you quantify
  this?](#q5-which-proteins-are-more-similar-to-each-other-in-their-b-factor-trends-how-could-you-quantify-this)
- [They have the same lengths so we need another way to differntiate
  them
  by.](#they-have-the-same-lengths-so-we-need-another-way-to-differntiate-them-by)
- [Q6. How would you generalize the original code above to work with any
  set of input protein
  structures?](#q6-how-would-you-generalize-the-original-code-above-to-work-with-any-set-of-input-protein-structures)

## Section 1: Improving analysis code by writing functions

``` r
library(bio3d)
```

# Part A: Improving the code

``` r
# Original data frame
df <- data.frame(a = 1:10,b = seq(200, 400, length.out = 10),c = 11:20,d = NA
)

# Create a normalization function
normalize <- function(x) {

  if (all(is.na(x))) {
    return(x)
  }

  min_value <- min(x, na.rm = TRUE)
  max_value <- max(x, na.rm = TRUE)

  if (min_value == max_value) {
    return(rep(0, length(x)))
  }

  result <- (x - min_value) / (max_value - min_value)

  return(result)
}

# Apply the function to all columns
df[] <- lapply(df, normalize)

# Display results
print(df)
```

               a         b         c  d
    1  0.0000000 0.0000000 0.0000000 NA
    2  0.1111111 0.1111111 0.1111111 NA
    3  0.2222222 0.2222222 0.2222222 NA
    4  0.3333333 0.3333333 0.3333333 NA
    5  0.4444444 0.4444444 0.4444444 NA
    6  0.5555556 0.5555556 0.5555556 NA
    7  0.6666667 0.6666667 0.6666667 NA
    8  0.7777778 0.7777778 0.7777778 NA
    9  0.8888889 0.8888889 0.8888889 NA
    10 1.0000000 1.0000000 1.0000000 NA

# Part B: Protein Analysis

``` r
library(bio3d)

# Read protein structures
s1 <- read.pdb("4AKE")
```

      Note: Accessing on-line PDB file

``` r
s2 <- read.pdb("1AKE")
```

      Note: Accessing on-line PDB file
       PDB has ALT records, taking A only, rm.alt=TRUE

``` r
s3 <- read.pdb("1E4Y")
```

      Note: Accessing on-line PDB file

``` r
# Select chain A and alpha-carbon atoms
s1.chainA <- trim.pdb(s1, chain = "A", elety = "CA")
s2.chainA <- trim.pdb(s2, chain = "A", elety = "CA")
s3.chainA <- trim.pdb(s3, chain = "A", elety = "CA")

# Extract B-factor values
s1.b <- s1.chainA$atom$b
s2.b <- s2.chainA$atom$b
s3.b <- s3.chainA$atom$b

# Plot each protein
plotb3(s1.b, sse = s1.chainA, typ = "l",
       ylab = "B-factor", main = "4AKE")
```

![](class06hw_files/figure-commonmark/unnamed-chunk-3-1.png)

``` r
plotb3(s2.b, sse = s2.chainA, typ = "l",
       ylab = "B-factor", main = "1AKE")
```

![](class06hw_files/figure-commonmark/unnamed-chunk-3-2.png)

``` r
plotb3(s3.b, sse = s3.chainA, typ = "l",
       ylab = "B-factor", main = "1E4Y")
```

![](class06hw_files/figure-commonmark/unnamed-chunk-3-3.png)

# Q1. What type of object is returned from the read.pdb() function?

``` r
class(s1)
```

    [1] "pdb" "sse"

# Q2. What does the `trim.pdb()` function do?

- The `trim.pdb()` function pulls specific parts of the pdb structure
  based of your selected criteria.

# Q3. What input parameter would turn off the marginal black and grey rectangles in the plots and what do they represent in this case?

To remove the marginal black and grey rectangles, I will use the
function `sse=NULL` (as shown below). The rectangles represent the alpha
helicases beta strands.

``` r
plotb3(s1.b, sse = NULL, typ = "l",
       ylab = "B-factor")
```

![](class06hw_files/figure-commonmark/unnamed-chunk-5-1.png)

# Q4. What would be a better plot to compare across the different proteins?

A better plot would be the an overlaid line plot, as it would allow the
trends of the three proteins to be visible.

# Q5. Which proteins are more similar to each other in their B-factor trends. How could you quantify this?

``` r
# Check the lengths of the B-factor vectors
length(s1.b)
```

    [1] 214

``` r
length(s2.b)
```

    [1] 214

``` r
length(s3.b)
```

    [1] 214

# They have the same lengths so we need another way to differntiate them by.

``` r
# Combine B-factor values
bfactors <- rbind(s1.b, s2.b, s3.b)

# Name the rows
rownames(bfactors) <- c("4AKE", "1AKE", "1E4Y")

# Calculate distances
d <- dist(bfactors)

# Perform hierarchical clustering
hc <- hclust(d)

# Generate dendrogram
plot(hc, main = "Protein B-factor Similarity")
```

![](class06hw_files/figure-commonmark/unnamed-chunk-7-1.png)

# Q6. How would you generalize the original code above to work with any set of input protein structures?

- other pdf
