
PROJECT <- Sys.getenv("PROJECT")

WORKSPACE <- file.path(
    PROJECT,
    "Outputs/FT3/FT3_complete_workspace.RData"
)

stopifnot(file.exists(WORKSPACE))

ws <- new.env()

objects <- load(WORKSPACE, envir = ws)

cat("\n===== WORKSPACE OBJECTS =====\n")

for (nm in objects) {

    obj <- get(nm, envir = ws)

    cat(
        "\nObject:", nm,
        "\nClass:", paste(class(obj), collapse = ", "),
        "\nSize:", format(object.size(obj), units = "auto"),
        "\n"
    )

    if (is.data.frame(obj) || is.matrix(obj)) {

        cat(
            "Dimensions:",
            nrow(obj), "x", ncol(obj), "\n"
        )

        cat(
            "Columns:",
            paste(colnames(obj), collapse = ", "),
            "\n"
        )
    }
}

cat("\n===== HARMONIZED DATA CANDIDATES =====\n")

required <- c(
    "SNP",
    "beta.exposure",
    "beta.outcome",
    "se.exposure",
    "se.outcome"
)

for (nm in objects) {

    obj <- get(nm, envir = ws)

    if (
        is.data.frame(obj) &&
        all(required %in% names(obj))
    ) {

        cat("\nObject:", nm, "\n")
        cat("Rows:", nrow(obj), "\n")
        cat("Unique SNPs:", length(unique(obj$SNP)), "\n")

        print(unique(obj$SNP))

        if ("id.outcome" %in% names(obj)) {

            cat(
                "Unique outcomes:",
                length(unique(obj$id.outcome)),
                "\n"
            )

            print(table(obj$id.outcome))
        }

        cat("\nFirst three rows:\n")
        print(head(obj, 3))
    }
}

cat("\n===== INSPECTION COMPLETE =====\n")

