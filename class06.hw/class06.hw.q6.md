# Class06.HW.Q6
Joselyne Rangel (A17319396)

- [Q6. How would you generalize the original code above to work with any
  set of input protein structures? (work shown
  below)](#q6-how-would-you-generalize-the-original-code-above-to-work-with-any-set-of-input-protein-structures-work-shown-below)
- [Function: `plot_protein()`](#function-plot_protein)
- [Input:](#input)
- [Output:](#output)
- [Make sure to run bio3d](#make-sure-to-run-bio3d)
- [The function:](#the-function)
- [The function demonstrating that it is
  working](#the-function-demonstrating-that-it-is-working)

## Q6. How would you generalize the original code above to work with any set of input protein structures? (work shown below)

- In order to generalize the original cide to work with any set of input
  protein structures the function `plot_protein()` was used, as it can
  take pdb id and chaid id as inputs. Its purpose is to read a protein
  structure, selects the specified chain, extracts alpha-carbon atoms
  and their B-factor values,and generates a B-factor plot.
- The function was then demonstrated as working using the PDB structures
  4AKE, 1AKE, and 1E4Y. Each example is produces a separate B-factor
  plot without requiring the original code to be rewritten.

# Function: `plot_protein()`

# Input:

- pdb_id - The PDB ID of the protein being analyzed.
- chain_id - The chain to analyze (default is chain A).

# Output:

- A line plot displaying B-factor values across the protein.
- The B-factor values are also returned invisibly.

# Make sure to run bio3d

``` r
library(bio3d)
```

# The function:

``` r
plot_protein <- function(pdb_id, chain_id = "A") {

  # Read the PDB structure
  protein <-read.pdb(pdb_id)

  # Select the specified chain and alpha-carbon atoms
  protein_chain <- trim.pdb(protein,
                            chain = chain_id,
                            elety = "CA")

  # Extract B-factor values
  b_factors <- protein_chain$atom$b

  # Check for missing atoms
  if (length(b_factors) == 0) {
    stop("No alpha-carbon atoms found in the selected chain.")
  }

  # Generate the B-factor plot
  plotb3(b_factors,
         sse = protein_chain,
         typ = "l",
         ylab = "B-factor",
         main = paste("Protein:", pdb_id,
                      "- Chain:", chain_id))

  # Return B-factor values
  invisible(b_factors)
}
```

# The function demonstrating that it is working

``` r
# Example 1
plot_protein("4AKE")
```

      Note: Accessing on-line PDB file

![](class06.hw.q6_files/figure-commonmark/unnamed-chunk-3-1.png)

``` r
# Example 2
plot_protein("1AKE")
```

      Note: Accessing on-line PDB file
       PDB has ALT records, taking A only, rm.alt=TRUE

![](class06.hw.q6_files/figure-commonmark/unnamed-chunk-3-2.png)

``` r
# Example 3
plot_protein("1E4Y")
```

      Note: Accessing on-line PDB file

![](class06.hw.q6_files/figure-commonmark/unnamed-chunk-3-3.png)
