Hermes.md This file provides guidance to Hermes Agent when working with R code in this repository.

Analysis Overview The analysis has three sections. The first section provides details on the geospatial methods used to extract the spatial data (raster, point, and vector). The second section is a procedure to find the best predictor covariates and best distribution model fit. The third part is a Hurdle Regression Model taking in to account spatial autocorrelation. These methods specifically pertain to the explanation of how each variable used in the final regression model and R spatial tools used to extract these variables.

Documentation Run devtools::document() after changing any roxygen2 docs. Every user facing function should be exported and have roxygen2 documentation. Whenever you add a new documentation file, make sure to also add the topic name to \_pkgdown.yml. Run pkgdown::check_pkgdown() to check that all topics are included in the reference index.

Use sentence case for all headings Any user facing changes should be briefly described in a bullet point at the top of NEWS.md, following the tidyverse style guide (https://style.tidyverse.org/news.html). Code style.

Use newspaper style/high-level first function organisation. Main logic at the top and helper functions should come below.

Don't define functions inside other functions unless they are very brief.

Always add explanatory comments to make the code readable.

Implement error messages and follow the tidyverse style guide (https://style.tidyverse.org/errors.html) by running styler::style_pkg()

Architecture Core Components

lubridate force_tz with_tz hours parse_date_time

Key Design Patterns S7 Type System: Uses S7 for structured data types (https://github.com/RConsortium/S7)

Key concepts:

Classes: Define classes with new_class(), specifying a name and properties (typed data fields). Properties are accessed using \@ syntax Generics and methods: Create generic functions with new_generic() and register class-specific implementations using method (generic, class) \<- implementation Inheritance: Classes can inherit from parent classes using the parent argument, enabling code reuse through method dispatch up the class hierarchy Validation: Properties are automatically type-checked based on their definitions Basic example:

# Define a class

Dog \<- new_class("Dog", properties = list( name = class_character, age = class_numeric ))

# Create an instance

lola \<- Dog(name = "Lola", age = 11)

# Access properties

lola\@age \# 11

# Define generic and method

speak \<- new_generic("speak", "x") method(speak, Dog) \<- function(x) "Woof" speak(lola) \# "Woof" Development Notes Testing Strategy

Code Organization Collate field in DESCRIPTION defines file loading order Provider files follow a consistent naming pattern Utility functions grouped by purpose (utils\_\*.R) Standalone imports minimize external dependencies

Documentation Roxygen2 comments for all exported functions Vignettes demonstrate key use cases

Type definitions for tool parameters and structured outputs Final result checking and validation:

Key Files Core Implementation R/
