\name{predict.omicsbag_model_fit}
\alias{predict.omicsbag_model_fit}
\title{Predict from a fitted OmicsBag learner model}
\description{Predict on new samples using a fitted learner model.}
\usage{
\method{predict}{omicsbag_model_fit}(object, newdata, ...)
}
\arguments{
\item{object}{An \code{omicsbag_model_fit} returned by
\code{omicsbag_learner_fit()}.}
\item{newdata}{Finite numeric samples-by-features matrix with columns matching
the training features.}
\item{...}{Additional arguments passed to \code{omicsbag_learner_predict()},
including \code{prediction_type}.}
}
\value{Standardized predictions: a numeric vector for scalar responses, a
samples-by-classes matrix for multinomial outcomes, or a samples-by-responses
matrix for mgaussian outcomes.}
