# Class 6: R Functions
Joselyne Rangel (A17319296)

- [Background](#background)
- [A first function](#a-first-function)
- [Write a generate_dna() function](#write-a-generate_dna-function)
- [A new generate protein function](#a-new-generate-protein-function)
- [BLASTp search against nr — are your peptides “unique in
  nature”?](#blastp-search-against-nr--are-your-peptides-unique-in-nature)

## Background

All functions in R have at least 3 things:

- a *name* (we pick that and use it to call the function)
- input *arguments* (one or more comma separated inputs that go inside
  the brackets when we call the function)
- the *body* (the lines of R code that do the work of the function)

## A first function

Here we will create a function `add()` to add numbers together.

> **Q1a.** Your first version of the function should add two input
> numbers together. For example, add(4, 7) should return 11. Input
> arguments can have defaults.

``` r
add <- function(x,y=0,z=0) {
  x + y
}
```

Let’s test our new function.

``` r
add(4,7)
```

    [1] 11

How about:

``` r
add(10)
```

    [1] 10

> **Q1b.** For you second version, adapt your first function so it can
> take a single input vector or two inputs as before. For example,
> add(4, 7) and add( c(4,7,10) ).

``` r
add <- function(x=0,y=0,z=0) {
  sum(x,y)
}
```

``` r
add (4,7)
```

    [1] 11

``` r
add (4,7,10) 
```

    [1] 11

> **Q1C.** Finally, on your own (outside of class) create a third
> version of your function that can add any number of inputs that the
> user provides. For example, add(1, 2, 3, -4) should return 2.

``` r
add <- function(...) {
  sum(...)
}
```

``` r
add(1,2,3,-4)
```

    [1] 2

## Write a generate_dna() function

> **Q2a.** Your first version should return a multi-element vector of
> single character nucleotides. For example `generate_dna(6)` might
> return “A”, “T”, “T”, “G”, “A”, “C”.

Useful base R functions that you may (or may not) find useful for this
lab include: `sample()`, `paste()`, `paste0()`, `if()`, `for()`,
`sapply()`, `nchar()`, and `cat()`.

The `sample()` function looks useful. There are two **required
arguments** (i.e inputs I must give that don’t have a default value)

``` r
sample(x=1:10, size=4)
```

    [1]  2 10  1  4

We can use this with “A” “C” “G” and “T” as input x to make random
nucleotide sequences:

``` r
sample(x=c("A","C","G","T"), size=15, replace=TRUE)
```

     [1] "G" "A" "T" "C" "G" "G" "C" "G" "T" "T" "A" "C" "C" "A" "G"

Awesome! We have a working snipt of code that does something useful!
This can serve as the “body” of our first `generate_dna()` function.

``` r
generate_dna <- function(len) {sample(x=c("A","C","G","T"), size=len, replace=TRUE)
  }
```

``` r
generate_dna(6)
```

    [1] "C" "A" "T" "G" "T" "A"

> **Q2b.** Your second version should optionally be able to return
> either a multi-element vector of single character nucleotides (as
> before) or a single character string (not a vector of single letters
> but a singe vector of multiple letters). For example “AAGGCTG”.

The functions `paste()`, `paste0()`, and `if()` will be useful here…

``` r
paste( c("A","C","A"), collapse = "" )
```

    [1] "ACA"

``` r
flag <- FALSE
if(flag) {
  cat("Look at me! We are in here")
} else {
  cat("NOOOOOOOOO!")
}
```

    NOOOOOOOOO!

Let’s combine these two things into our new improved function:

``` r
s <- generate_dna <- function(len) {sample(x=c("A","C","G","T"), size=len, replace=TRUE)
  s
} 
```

``` r
generate_dna <- function(len, collapse= FALSE) {
  
  # Make a single nucleotide vector
s <- sample(x=c("A","C","G","T"), size=len, replace=TRUE ) 

if(collapse) {
   # Make a single element vector 
  s <- paste( s, collapse = "")
  # cat("You picked TRUE!")
}
return(s)
}
```

``` r
generate_dna(6, collapse = T)
```

    [1] "GACGCT"

``` r
generate_dna(6, collapse = F)
```

    [1] "A" "T" "A" "A" "G" "C"

``` r
generate_dna(6)
```

    [1] "G" "G" "G" "A" "C" "A"

> **Q2c.** Finally, create a final version of your function that prints
> out a FASTA format sequence with an id line indicating the sequence
> length.

``` r
len <- 90 
paste(">length", len, sep="")
```

    [1] ">length90"

``` r
generate_dna <- function(len, fasta= FALSE) {
  
  # Make a single nucleotide vector
s <- sample(x=c("A","C","G","T"), size=len, replace=TRUE ) 

if(fasta) {
 id <- paste(">length", len, sep="")
   # Make a single element vector 
  s <- paste( s, collapse = "")
  ## Add a FASTA >id line
  id <- paste(">length", len, sep="")
  s <- paste(id, s, sep="\n")
  cat(s)
  
}
return(s)
}
```

``` r
x <- generate_dna(10,fasta=T)
```

    >length10
    TACTGTAAAA

## A new generate protein function

> **Q3.** Write a function generate_protein() that returns a random
> peptide/protein sequence of a length specified by the user. For
> example generate_protein(6) might return “WQRTAG”.

``` r
## From page 1 from lab-sheet
# The 20 amino acids 
aa <- c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", "L", "K", "M", "F", "P", "S",
"T", "W", "Y", "V")
#Multi-element nucelotide vector 
s <- sample(aa, size=len, replace=TRUE)
```

``` r
generate_protein <- function(len, fasta= FALSE) {
  
  ## From page 1 from lab-sheet
# The 20 amino acids 
aa <- c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", "L", "K", "M", "F", "P", "S",
"T", "W", "Y", "V")

#Multi-element amino acid vector
s <- sample(x=aa, size=len, replace=TRUE ) 

if(fasta) {
   # Make a single element vector 
  s <- paste( s, collapse = "")

    ## Add a FASTA >id line
  id <- paste(">length", len, sep="")
  s <- paste(id, s, sep="\n")
  cat(s)
  
}
return(s)
}
```

``` r
x <- generate_protein(6, fasta=TRUE)
```

    >length6
    IEVWAK

> **Q4.** Adapt and use your `generate_protein()` function to generate a
> series of random protein sequences ranging from 6 to 13 amino acids in
> length (one sequence per length). Take advantage of the base R
> function `for()` or `sapply()` so that you do not have to call
> `generate_protein()` eight times by hand.

``` r
x <- generate_protein(6, fasta=T)
```

    >length6
    FNGQPC

``` r
x <- generate_protein(7, fasta=T)
```

    >length7
    NSKENRY

``` r
x <- generate_protein(8, fasta=T)
```

    >length8
    FLGCSHIQ

``` r
x <- generate_protein(9, fasta=T)
```

    >length9
    GAWIFVQIY

``` r
x <- generate_protein(10, fasta=T)
```

    >length10
    GFPTRIAWFA

``` r
x <- generate_protein(11, fasta=T)
```

    >length11
    TKFDILGTDYI

``` r
x <- generate_protein(12, fasta=T)
```

    >length12
    CHMPGLSRPSPG

``` r
x <- generate_protein(13, fasta=T)
```

    >length13
    GRSAEAHCGQGMF

We can do this with a `for()` loop: A `for()` loop iterates over each
element of a sequence and ececited a block of code for each open one:

``` r
for(i in 1:10) {
  cat(i,"\n")
}
```

    1 
    2 
    3 
    4 
    5 
    6 
    7 
    8 
    9 
    10 

``` r
for(len in 6:13) {
  #cat("length =","\n")
  x <- generate_protein(len, fasta=T)
}
```

    >length6
    NTRWAQ>length7
    SLIRRGR>length8
    PQAVQGFH>length9
    CKYCDQIKE>length10
    YPFDDKLHIT>length11
    LKGTMTQQQGQ>length12
    NRSQMGNIAWDL>length13
    APIEMHNLLMMSA

``` r
sapply(3:13, generate_protein, fasta=T)
```

    >length3
    LGE>length4
    AWIY>length5
    TVLAY>length6
    AHLRWQ>length7
    RKHTCKN>length8
    MIVRMGSK>length9
    QCFFTMLVA>length10
    SSGFSDTAQD>length11
    NLDLFYNTYEG>length12
    DLEMKITGMMRD>length13
    FQAYVCWQIIAIK

     [1] ">length3\nLGE"            ">length4\nAWIY"          
     [3] ">length5\nTVLAY"          ">length6\nAHLRWQ"        
     [5] ">length7\nRKHTCKN"        ">length8\nMIVRMGSK"      
     [7] ">length9\nQCFFTMLVA"      ">length10\nSSGFSDTAQD"   
     [9] ">length11\nNLDLFYNTYEG"   ">length12\nDLEMKITGMMRD" 
    [11] ">length13\nFQAYVCWQIIAIK"

## BLASTp search against nr — are your peptides “unique in nature”?

> **Q5.** Take your FASTA-formatted peptides from Q4 and run them as a
> single BLASTp search against the Non-redundant protein sequences (nr)
> database at https://blast.ncbi.nlm.nih.gov/.

| length(aa) | % Coverage | % Identity | Unique (Y/N) |
|------------|------------|------------|--------------|
| 6          | 100%       | 100%       | N            |
| 7          | 100%       | 100%       | N            |
| 8          | 100%       | 100%       | N            |
| 9          | 89%        | 100%       | Y            |
| 10         | 100%       | 90%        | Y            |
| 11         | 91%        | 62.50%     | Y            |
| 12         | 83%        | 90%        | Y            |
| 13         | 85%        | 76.92%     | Y            |

> **Q5a.** At which sequence length do your randomly generated peptides
> start to look “unique in nature” (i.e. no 100% coverage + 100%
> identity hit)?

- My randomly generated peptides start to look unique at 9 amino acids.

> **Q5b.** Speculate why very short random peptides are almost always
> found in nr, while longer ones typically are not. Your answer should
> refer both to the size of the sequence space (20𝐿 for a peptide of
> length 𝐿) and to the size of the known protein universe.

- As peptide length (20L) increases, so does the number of potential
  amino acid sequences.
- Shorter amino acid combinations are more likely to arise naturally
  since there are so many different protein sequences in the known
  protein universe. However, exact matches become less likely as peptide
  length increases since there are far more potential sequences than
  those found in known proteins.

> **Q6.** In 3–6 sentences total and using your Q5 data and the
> reasoning from Q5b, what do you think this minimum length is and why
> might it be a bad design choice for the immune system to present very
> short peptides?

- I believe the minimum peptide length should be around 9 amino acids
  because that is when my random peptides began to show uniqueness.
  Since shorter peptides have a small sequence space (20L), they are
  more likely to be found in several unrelated proteins. The immune
  system may have trouble differentiating between foreign and our own
  body’s proteins, since they might have similar peptide sequences.
