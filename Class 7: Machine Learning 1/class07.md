# Class 07: Machine Learning 1
Joselyne Rangel (A17319396)

- [Background](#background)
- [K-means](#k-means)
- [Hierarchical Clustering](#hierarchical-clustering)
- [Principal Component Analaysis
  (PCA)](#principal-component-analaysis-pca)
  - [Analysis of UK food data](#analysis-of-uk-food-data)
  - [Data Import](#data-import)
- [Spotting Major Differences and
  Trends](#spotting-major-differences-and-trends)
  - [Pairs plots and heatmaps](#pairs-plots-and-heatmaps)
- [PCA to the rescue!](#pca-to-the-rescue)
- [Digging Deeper (variable
  loadings)](#digging-deeper-variable-loadings)

## Background

Today we will explore some core machine learning method that are very
popular in bioinformatics. These include **clustering** and
**dimensionallity reduction**

## K-means

The main function in “base R” for K-means clustering is called
`kmeans()`

Before we go too deep, let’s make up some “simple” data that we can
cluster and know if we are getting good results or not. To do this we
can use the `norm()` function.

``` r
rnorm(10) 
```

     [1] -0.6466662 -1.6523102 -1.1374881 -0.8096515  0.4653848  0.6657705
     [7]  0.8141265 -0.5056885  1.0142155  0.1542217

``` r
hist( rnorm(10000) )
```

![](class07_files/figure-commonmark/unnamed-chunk-2-1.png)

Give me 30 points centered at -3 and a second set with a mean of +3

``` r
tmp <- c(rnorm(30, mean=-3),rnorm(30, mean=+3) )

x <- cbind(x=tmp, y=rev(tmp))
x
```

                  x         y
     [1,] -4.558526  3.540405
     [2,] -1.884732  4.174120
     [3,] -3.696665  3.509449
     [4,] -1.444640  4.454201
     [5,] -4.084299  2.466917
     [6,] -4.504676  2.049983
     [7,] -3.684595  2.478710
     [8,] -1.161387  4.070587
     [9,] -2.761977  4.201720
    [10,] -2.990123  2.620660
    [11,] -3.320034  3.721974
    [12,] -3.564515  3.642340
    [13,] -2.967264  2.551800
    [14,] -2.050594  2.321645
    [15,] -3.561983  3.141834
    [16,] -2.664393  3.889385
    [17,] -2.668642  3.743984
    [18,] -2.485708  3.640805
    [19,] -4.245483  2.176143
    [20,] -2.693280  1.783725
    [21,] -3.737037  3.886015
    [22,] -3.081157  1.855920
    [23,] -1.809065  2.529819
    [24,] -3.659052  3.515639
    [25,] -5.188982  3.075750
    [26,] -2.312656  3.992245
    [27,] -3.241524  2.817231
    [28,] -3.649454  3.376254
    [29,] -2.491011  3.659645
    [30,] -1.640524  5.004560
    [31,]  5.004560 -1.640524
    [32,]  3.659645 -2.491011
    [33,]  3.376254 -3.649454
    [34,]  2.817231 -3.241524
    [35,]  3.992245 -2.312656
    [36,]  3.075750 -5.188982
    [37,]  3.515639 -3.659052
    [38,]  2.529819 -1.809065
    [39,]  1.855920 -3.081157
    [40,]  3.886015 -3.737037
    [41,]  1.783725 -2.693280
    [42,]  2.176143 -4.245483
    [43,]  3.640805 -2.485708
    [44,]  3.743984 -2.668642
    [45,]  3.889385 -2.664393
    [46,]  3.141834 -3.561983
    [47,]  2.321645 -2.050594
    [48,]  2.551800 -2.967264
    [49,]  3.642340 -3.564515
    [50,]  3.721974 -3.320034
    [51,]  2.620660 -2.990123
    [52,]  4.201720 -2.761977
    [53,]  4.070587 -1.161387
    [54,]  2.478710 -3.684595
    [55,]  2.049983 -4.504676
    [56,]  2.466917 -4.084299
    [57,]  4.454201 -1.444640
    [58,]  3.509449 -3.696665
    [59,]  4.174120 -1.884732
    [60,]  3.540405 -4.558526

``` r
plot(x)
```

![](class07_files/figure-commonmark/unnamed-chunk-4-1.png)

Now let’s try `kmeans()` on this input data `x`

``` r
k <- kmeans(x, centers=2)
k
```

    K-means clustering with 2 clusters of sizes 30, 30

    Cluster means:
              x         y
    1 -3.060133  3.263115
    2  3.263115 -3.060133

    Clustering vector:
     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

    Within cluster sum of squares by cluster:
    [1] 47.7284 47.7284
     (between_SS / total_SS =  92.6 %)

    Available components:

    [1] "cluster"      "centers"      "totss"        "withinss"     "tot.withinss"
    [6] "betweenss"    "size"         "iter"         "ifault"      

To get to the results we can use `k$size` etc. to access each componenet
result:

> Q. How many points are in each cluster?

``` r
k$size 
```

    [1] 30 30

> Q. Which “componenent” of your results object details cluster
> membership?

``` r
k$cluster
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

> 17. Which “componenent” of your results object details cluster
>     centers?

``` r
k$center
```

              x         y
    1 -3.060133  3.263115
    2  3.263115 -3.060133

> Q. Make a results figure of our data with points colored by cluster
> along with cluster centers?

``` r
plot(x, col=k$cluster)
points(k$centers, col="blue", pch=15)
```

![](class07_files/figure-commonmark/unnamed-chunk-9-1.png)

> Q. Run kmeans again and cluster into 4 clusters producing a results
> figure with points colored by cluster and showing the cluster centers?

``` r
k4 <- kmeans(x, centers=4)
plot(x,col=k4$cluster)+
points(k4$centers, pch=15)
```

![](class07_files/figure-commonmark/unnamed-chunk-10-1.png)

    integer(0)

> **N.B** You need to tell K-means the number of clusters (i.e. set
> `centers=2`)!!

One approach is to try different values for `centers` and then pick the
best one:

``` r
ans <- NULL 

for(i in 1:10) {
 
km <- kmeans(x, centers = i)
ans <- c(ans, km$tot.withinss)

}
```

``` r
plot(ans, typ="o", 
     xlab="Number of clusters", 
     ylab="Total sum of Squares Distance")
```

![](class07_files/figure-commonmark/unnamed-chunk-12-1.png)

## Hierarchical Clustering

The main function in “base” R for is called `hclust()`

``` r
d <- dist(x)
hc <- hclust(d)
hc
```

    Call:
    hclust(d = d)

    Cluster method   : complete 
    Distance         : euclidean 
    Number of objects: 60 

``` r
#hclust()
```

``` r
plot(hc)
abline(h=8, col="red")
```

![](class07_files/figure-commonmark/unnamed-chunk-14-1.png)

Once we have our `hclust()` object (our “tree” or “cluster dendrogram”)
we can “cut” tje tree to reveal the clustering pateern:

``` r
cutree(hc, h=8)
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

You can use either `h=` or `k=` arguments to `cutree()`

``` r
cutree(hc, k=4)
```

     [1] 1 2 1 2 1 1 1 2 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 3 4 4 4 4 4 4 4
    [39] 4 4 4 4 4 4 4 4 4 4 4 4 4 4 3 4 4 4 3 4 3 4

> Q. Make a plot of input data `x` with your clusters from `hclust()`
> (i.e colored by cluster membership from cutting the tree)?

``` r
grps <- cutree(hc, h=8) 
grps
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

``` r
plot(x, col=grps)
```

![](class07_files/figure-commonmark/unnamed-chunk-18-1.png)

## Principal Component Analaysis (PCA)

PCA is a dimensionality reduction method that is populat for revealing
patterns in complex datasets.

### Analysis of UK food data

Let’s look at some data on eating habits of folks from the UK to see if
there are patterns and trends that have some regions being distinct from
others.

### Data Import

The data is made available in CSV fromat so we can use `read.csv()`:

``` r
x <- read.csv("https://tinyurl.com/UK-foods", row.names=1)
x
```

                        England Wales Scotland N.Ireland
    Cheese                  105   103      103        66
    Carcass_meat            245   227      242       267
    Other_meat              685   803      750       586
    Fish                    147   160      122        93
    Fats_and_oils           193   235      184       209
    Sugars                  156   175      147       139
    Fresh_potatoes          720   874      566      1033
    Fresh_Veg               253   265      171       143
    Other_Veg               488   570      418       355
    Processed_potatoes      198   203      220       187
    Processed_Veg           360   365      337       334
    Fresh_fruit            1102  1137      957       674
    Cereals                1472  1582     1462      1494
    Beverages                57    73       53        47
    Soft_drinks            1374  1256     1572      1506
    Alcoholic_drinks        375   475      458       135
    Confectionery            54    64       62        41

> Q1. How many rows and columns are in your new data frame named x? What
> R functions could you use to answer this questions?

``` r
nrow(x)
```

    [1] 17

``` r
ncol(x)
```

    [1] 4

> Q2. Which approach to solving the ‘row-names problem’ mentioned above
> do you prefer and why? Is one approach more robust than another under
> certain circumstances?

- I preferred `read.csv(url, row.names = 1)` because it correctly
  assigns row names during import. Repeating the manual approach with x
  \<- x\[,-1\] would delete another column each time.

## Spotting Major Differences and Trends

Some plots:

``` r
barplot(as.matrix(x), beside=T, col=rainbow(nrow(x)))
```

![](class07_files/figure-commonmark/unnamed-chunk-21-1.png)

> Q3: Changing what optional argument in the above barplot() function
> results in the following plot?

- Changing the beside argument from TRUE to FALSE, will create a stacked
  bar plot instead.

``` r
barplot(as.matrix(x), beside=FALSE, col=rainbow(nrow(x)) )
```

![](class07_files/figure-commonmark/unnamed-chunk-22-1.png)

### Pairs plots and heatmaps

One plot that can be useful for relatively small dataset is a `pairs()`
plot:

> Q5: We can use the pairs() function to generate all pairwise plots for
> our countries. Can you make sense of the following code and resulting
> figure? What does it mean if a given point lies on the diagonal for a
> given plot?

- The pairs plot compares the food consumption values between each pair
  of countries. Each point represents a food type. If a point lies on
  the diagonal for a given plot, it means the two countries consume the
  same amount of that food.

``` r
pairs(x, col=rainbow(nrow(x)), pch=16)
```

![](class07_files/figure-commonmark/unnamed-chunk-23-1.png)

> **Key point**: Even relatively small datasets can prove challenging to
> interpret

Given that it is quite difficult to make sense of even this relatively
small data set. Hopefully, we can clearly see that a powerful analytical
method is absolutely necessary if we wish to observe trends and patterns
in larger datasets. heatmap:

> Q6. Based on the pairs and heatmap figures, which countries cluster
> together and what does this suggest about their food consumption
> patterns? Can you easily tell what the main differences between N.
> Ireland and the other countries of the UK in terms of this data-set?

- England, Wales, and Scotland cluster more closely together, suggesting
  relatively similar food consumption patterns, while Northern Ireland
  is more distinct.
- Looking at the data, Northern Ireland has higher fresh potato
  consumption and lower fresh fruit and alcoholic drink consumption than
  the other countries.

## PCA to the rescue!

The main function in “base” R for PCA is called `prcomp()`:

This function will require the transpose of our dataset

``` r
pca <- prcomp( t(x) )
```

we can see how well our PCA results are doing in terms of the *varance
captured* from the original data in each PC.

``` r
summary(pca)
```

    Importance of components:
                                PC1      PC2      PC3       PC4
    Standard deviation     324.1502 212.7478 73.87622 3.176e-14
    Proportion of Variance   0.6744   0.2905  0.03503 0.000e+00
    Cumulative Proportion    0.6744   0.9650  1.00000 1.000e+00

I can see what is in my `pca` result object by:

``` r
attributes(pca)
```

    $names
    [1] "sdev"     "rotation" "center"   "scale"    "x"       

    $class
    [1] "prcomp"

Of these `pca$x` us our main result. We can use it to make a results
figure often called a PCA plot (or score-plot).

``` r
pca$x
```

                     PC1         PC2        PC3           PC4
    England   -144.99315   -2.532999 105.768945 -4.894696e-14
    Wales     -240.52915 -224.646925 -56.475555  5.700024e-13
    Scotland   -91.86934  286.081786 -44.415495 -7.460785e-13
    N.Ireland  477.39164  -58.901862  -4.877895  2.321303e-13

> Q7. Complete the code below to generate a plot of PC1 vs PC2. The
> second line adds text labels over the data points. (plot below)

- The missing values are PC1 on the x-axis and PC2 on the y-axis.
  Together they explain approximately 96.5% of the original variation.

> Q8. Customize your plot so that the colors of the country names match
> the colors in our UK and Ireland map and table at start of this
> document.

- I assigned separate colors to the four countries, making the PCA plot
  easier to read.

``` r
 library(ggplot2)

ggplot(pca$x) + 
  aes(PC1, PC2) + 
  geom_point(col=c("pink", "lightblue", "lightgreen","purple" ))
```

![](class07_files/figure-commonmark/unnamed-chunk-28-1.png)

## Digging Deeper (variable loadings)

A “loadings plot” can show us how the original dimensions/variables
contribute to our new PC axis. This is detailed in the `pca$rotation`
component of our result object:

> Q9: Generate a similar ‘loadings plot’ for PC2. What two food groups
> feature prominantely and what does PC2 maninly tell us about?

``` r
ggplot(pca$rotation) +
  aes(x = PC1, 
      y = reorder(rownames(pca$rotation), PC1)) +
  geom_col(fill = "hotpink") +
  xlab("PC1 Loading Score") +
  ylab("") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 9))
```

![](class07_files/figure-commonmark/unnamed-chunk-29-1.png)
