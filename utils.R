library(minfi)
library(ENmix)
library(limma)
library(dplyr)
library(tidyr)
library(knitr)

## Calculate M values
getM <- function(methylset, offset = 1) {
    M <- log2((getMeth(methylset) + offset) / (getUnmeth(methylset) + offset))
    M
}

## Plot quality control for raw data
rawQCplot <- function(rgset, methylset, filename = "RawQC.jpg") {
    jpeg(filename = filename, height = 1000, width = 1200)
    par(mfrow = c(3, 2)) # subplots: 3 rows & 2 columns

    # Plot red and green intensities together (use RGChannelSet)
    multifreqpoly(
        mat = log2(getGreen(rgset) + 1),
        col = "green",
        main = "Raw Red & Green Intensities",
        xlab = "Log2 Intensity",
        legend = NULL # remove legend
    )
    multifreqpoly(
        mat = log2(getRed(rgset) + 1),
        col = "red",
        append = TRUE, # use append to combine 2 plots
        legend = list(
            x = "left", # change legend position
            legend = c("Green", "Red"), # change legend values
            fill = c("green", "red") # change legend color
        )
    )

    # Plot methylated and unmethylated intensities together (use MethylSet)
    multifreqpoly(
        mat = log2(getMeth(methylset) + 1),
        col = "orange",
        main = "Raw Meth & Unmeth Intensities",
        xlab = "Log2 Intensity",
        legend = NULL
    )
    multifreqpoly(
        mat = log2(getUnmeth(methylset) + 1),
        col = "blue",
        append = TRUE,
        legend = list(
            x = "left",
            legend = c("Methylated", "Unmethylated"),
            fill = c("orange", "blue")
        )
    )

    # Plot summed meth and unmeth intensities
    multifreqpoly(
        mat = log2(getMeth(methylset) + getUnmeth(methylset) + 1),
        main = "Raw Sum of Meth & Unmeth Intensities",
        xlab = "Log2 Intensity",
        legend = list(
            x = "left",
            legend = colnames(methylset),
            fill = 1:ncol(methylset)
        )
    )

    # Plot combined meth and unmeth intensities
    multifreqpoly(
        mat = log2(rbind(getMeth(methylset) + 1, getUnmeth(methylset) + 1)),
        main = "Raw Combined Meth & Unmeth Intensities",
        xlab = "Log2 Intensity",
        legend = list(
            x = "left",
            legend = colnames(methylset),
            fill = 1:ncol(methylset)
        )
    )

    # Plot beta-values
    multifreqpoly(
        mat = getB(methylset),
        main = "Raw Beta-values",
        xlab = "Beta-value",
        legend = list(
            x = "top",
            legend = colnames(methylset),
            fill = 1:ncol(methylset)
        )
    )

    # Plot M-values
    multifreqpoly(
        mat = getM(methylset),
        main = "Raw M-values",
        xlab = "M-value",
        legend = list(
            x = "left",
            legend = colnames(methylset),
            fill = 1:ncol(methylset)
        )
    )

    dev.off() # close the plot
}

# Preprocessed data QC plotting function
preproQCplot <- function(methylset, filename = "PreProQC.jpg") {
    # Create a combined quality control plot
    jpeg(filename = filename, height = 1000, width = 1200)
    par(mfrow = c(3, 2)) # subplots: 3 rows & 2 columns

    # Which probes are green and red and TII
    color <- getAnnotation(methylset)$Color
    green <- color == "Grn"
    red <- color == "Red"
    t2 <- color == ""

    # Plot red and green intensities together
    multifreqpoly(
        mat = log2(rbind(
            getMeth(methylset)[green, ] + 1,
            getUnmeth(methylset)[(green | t2), ] + 1
        )),
        col = "green",
        main = "Preprocessed Red & Green Intensities",
        xlab = "Log2 Intensity",
        ylim = c(0, 35000),
        legend = NULL # remove legend
    )
    multifreqpoly(
        mat = log2(rbind(
            getMeth(methylset)[(red | t2), ] + 1,
            getUnmeth(methylset)[red, ] + 1
        )),
        col = "red",
        append = TRUE, # use append to combine 2 plots
        legend = list(
            x = "left", # change legend position
            legend = c("Green", "Red"), # change legend values
            fill = c("green", "red") # change legend color
        )
    )


    # Plot methylated and unmethylated intensities together (use MethylSet)
    multifreqpoly(
        mat = log2(getMeth(methylset) + 1),
        col = "orange",
        main = "Preprocessed Meth & Unmeth Intensities",
        xlab = "Log2 Intensity",
        ylim = c(0, 35000),
        legend = NULL
    )
    multifreqpoly(
        mat = log2(getUnmeth(methylset) + 1),
        col = "blue",
        append = TRUE,
        legend = list(
            x = "left",
            legend = c("Methylated", "Unmethylated"),
            fill = c("orange", "blue")
        )
    )

    # Plot summed meth and unmeth intensities
    multifreqpoly(
        mat = log2(getMeth(methylset) + getUnmeth(methylset) + 1),
        main = "Preprocessed Sum of Meth & Unmeth Intensities",
        xlab = "Log2 Intensity",
        legend = list(
            x = "left",
            legend = colnames(methylset),
            fill = 1:ncol(methylset)
        )
    )

    # Plot combined meth and unmeth intensities
    multifreqpoly(
        mat = log2(rbind(getMeth(methylset) + 1, getUnmeth(methylset)) + 1),
        main = "Preprocessed Combined Meth & Unmeth Intensities",
        xlab = "Log2 Intensity",
        legend = list(
            x = "left",
            legend = colnames(methylset),
            fill = 1:ncol(methylset)
        )
    )

    # Plot beta-values
    multifreqpoly(
        mat = getB(methylset),
        main = "Preprocessed Beta-values",
        xlab = "Beta-value",
        legend = list(
            x = "top",
            legend = colnames(methylset),
            fill = 1:ncol(methylset)
        )
    )

    # Plot M-values
    multifreqpoly(
        mat = getM(methylset),
        main = "Preprocessed M-values",
        xlab = "M-value",
        legend = list(
            x = "left",
            legend = colnames(methylset),
            fill = 1:ncol(methylset)
        )
    )

    dev.off() # close the plot
}
