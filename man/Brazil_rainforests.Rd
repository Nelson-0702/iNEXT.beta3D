\name{Brazil_rainforests}
\alias{Brazil_rainforests}
\docType{data}

\title{
  Brazil rainforests data (datatype = "abundance" for TD, PD, and FD)
}

\description{
  This dataset includes tree species abundance counts in two rainforests (Marim and Rebio2)
  in Brazil, collected by Magnago et al. (2014, 2015, 2017). Within each forest,
  there are two assemblages/habitats (Edge and Interior). The data differ slightly
  from those analyzed in Chao et al. (2023b), as seven species were removed from
  the original pooled data because phylogenetic information was unavailable for
  these species.
}

\usage{data(Brazil_rainforests)}

\format{
  \code{Brazil_rainforests} is a list containing two species-by-assemblage matrices.
  The two columns represent the Edge and Interior habitats. \cr

  A list of 2 matrices: \cr
  $ Marim: a matrix with 119 species (rows) and 2 assemblages (columns),
  \code{"Edge"} and \code{"Interior"}. \cr
  $ Rebio2: a matrix with 118 species (rows) and 2 assemblages (columns),
  \code{"Edge"} and \code{"Interior"}. \cr
}

\references{

  Chao, A., Thorn, S., Chiu, C.-H., Moyes, F., Hu, K.-H., Chazdon, R. L., Wu, J., Magnago, L. F. S.,
  Dornelas, M., Zelený, D., Colwell, R. K., and Magurran, A. E. (2023b).
  Rarefaction and extrapolation with beta diversity under a framework of Hill numbers:
  the iNEXT.beta3D standardization. Ecological Monographs, e1588.
  https://doi.org/10.1002/ecm.1588 \cr\cr

  Magnago, L. F. S., Edwards, D. P., Edwards, F. A., Magrach, A., Martins, S. V., and Laurance, W. F. (2014).
  Functional attributes change but functional richness is unchanged after fragmentation of Brazilian Atlantic forests.
  Journal of Ecology, 102, 475-485. \cr\cr

  Magnago, L. F. S., Magrach, A., Barlow, J., Schaefer, C. E. G. R., Laurance, W. F., Martins, S. V., and Edwards, D. P. (2017).
  Do fragment size and edge effects predict carbon stocks in trees and lianas in tropical forests?
  Functional Ecology, 31, 542-552. \cr\cr

  Magnago, L. F. S., Rocha, M. F., Meyer, L., Martins, S. V., and Meira-Neto, J. A. A. (2015).
  Microclimatic conditions at forest edges have significant impacts on vegetation structure in large Atlantic forest fragments.
  Biodiversity and Conservation, 24, 2305-2318.
}

\keyword{datasets}
