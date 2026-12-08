navyCol <- "#15283A"
outerBandCol <- "#2F7C8A"
innerBandCol <- "#4FB3BF"
outerFanCol <- "#24505E"
innerFanCol <- "#357F8C"
coralCol <- "#FF8A5B"
paperCol <- "#FFFFFF"
fontFamily <- "sans"

circlePath <- function(x, y, r, n = 200) {
  a <- seq(0, 2 * pi, length.out = n)
  cbind(x + r * cos(a), y + r * sin(a))
}

userLwd <- function(u) u * 96 * par("pin")[1] / diff(par("usr")[1:2])

## Hidden states (rings) follow a trend plus process noise and observations (dots) scatter
## around them with observation noise; the bands are 50% and 95% intervals. The forecast
## median is smooth since future process noise only shows up in the fan, which widens like
## a random walk: sd = sqrt(sdT^2 + h * processSd^2) h years ahead.
nFit <- 8
nYear <- 11
years <- 1:nYear
xOf <- function(t) -0.72 + (t - 1) * 1.3 / (nYear - 1)
trend <- c(0.4, 0.46, 0.53, 0.56, 0.51, 0.44, 0.41, 0.43, 0.455, 0.475, 0.495)
processNoise <- c(0.025, -0.015, 0.03, 0.03, -0.025, -0.02, -0.015, 0.02)
stateSd <- 0.025 + 0.01 * ((1:nFit - 1) / (nFit - 1))^2
processSd <- 0.0435
obsSd <- 0.06
obsError <- c(1.2, -1, -1.5, -1.4, 1, -1.2, 1.6, -0.9)

## Data units are stretched onto the badge
yScale <- 1.7
toY <- function(v) 0.06 + yScale * (v - 0.33)
stateY <- toY(trend + c(processNoise, processNoise[nFit] * 0.5^(1:(nYear - nFit))))
fitSdY <- yScale * stateSd
fanSdY <- function(t) yScale * sqrt(stateSd[nFit]^2 + (t - nFit) * processSd^2)
obsY <- stateY[1:nFit] + yScale * obsSd * obsError

nodeR <- 0.024
obsR <- 0.026
boatYear <- 4
boatLen <- 0.17

## Fish in the final forecast year: x offset, position in forecast sd units and length.
## The school sits at the median and +-1.25 sd, like draws from the predictive distribution.
singleFish <- data.frame(dx = 0.03, z = 0, len = 0.17)
fishSchool <- data.frame(dx = c(0.05, -0.01, 0), z = c(0, 1.25, -1.25), len = c(0.11, 0.1, 0.1))

bandPolygon <- function(t, mid, half) {
  cbind(xOf(c(t, rev(t))), c(mid + half, rev(mid - half)))
}

drawFish <- function(x, y, len) {
  bx <- seq(-0.5, 0.5, length.out = 100)
  bh <- 0.34 * sqrt(pmax(0, 0.25 - bx^2)) * (1.15 - 0.3 * bx)
  polygon(x + len * c(-0.12, 0.02, 0.14), y + len * c(0.15, 0.33, 0.16), col = paperCol, border = NA)
  polygon(x + len * c(-0.4, -0.75, -0.6, -0.75), y + len * c(0, 0.27, 0, -0.27), col = paperCol,
          border = NA)
  polygon(x + len * c(bx, rev(bx)), y + len * c(bh, -rev(bh)), col = paperCol, border = NA)
  gill <- circlePath(x + 0.34 * len, y, 0.16 * len)
  gill <- gill[gill[, 1] < x + 0.24 * len, ]
  lines(gill[order(gill[, 2]), ], col = navyCol, lwd = userLwd(0.008))
  polygon(circlePath(x + 0.3 * len, y + 0.05 * len, 0.045 * len), col = navyCol, border = NA)
}

## Boat coordinates are in boat lengths from the keel centre, rotated by the heel angle
drawBoat <- function(x, y, len, angle = 0) {
  place <- function(bx, by) {
    cbind(x + len * (bx * cos(angle) - by * sin(angle)), y + len * (bx * sin(angle) + by * cos(angle)))
  }
  w <- userLwd(0.006)
  lines(place(c(0.22, 0.52), c(0.7, 0.18)), col = paperCol, lwd = w)
  lines(place(c(0.22, -0.46), c(0.64, 0.14)), col = paperCol, lwd = w)
  lines(place(c(0.22, 0.22), c(0.12, 0.72)), col = paperCol, lwd = userLwd(0.012))
  polygon(place(c(-0.3, 0.04, 0.04, -0.3), c(0.1, 0.1, 0.4, 0.4)), col = paperCol, border = NA)
  polygon(place(c(-0.2, -0.05, -0.05, -0.2), c(0.24, 0.24, 0.33, 0.33)), col = navyCol, border = NA)
  polygon(place(c(-0.5, 0.58, 0.4, -0.42), c(0.13, 0.19, 0, 0)), col = paperCol, border = NA)
}

processArrow <- function(from, to, gapTo = nodeR + 0.006, lty = "solid", head = 0.03) {
  d <- (to - from) / sqrt(sum((to - from)^2))
  a <- from + d * (nodeR + 0.006)
  b <- to - d * gapTo
  n <- c(-d[2], d[1])
  polygon(rbind(b, b - d * head + n * 0.55 * head, b - d * head - n * 0.55 * head),
          col = paperCol, border = NA)
  b <- b - d * head * 0.8
  segments(a[1], a[2], b[1], b[2], col = paperCol, lwd = userLwd(0.01), lty = lty)
}

drawModel <- function(fish) {
  fit <- 1:nFit
  fanT <- seq(nFit, nYear, length.out = 200)
  fanMid <- approx(years, stateY, fanT)$y
  polygon(bandPolygon(fanT, fanMid, qnorm(0.975) * fanSdY(fanT)), col = outerFanCol, border = NA)
  polygon(bandPolygon(fanT, fanMid, qnorm(0.75) * fanSdY(fanT)), col = innerFanCol, border = NA)
  polygon(bandPolygon(fit, stateY[fit], qnorm(0.975) * fitSdY), col = outerBandCol, border = NA)
  polygon(bandPolygon(fit, stateY[fit], qnorm(0.75) * fitSdY), col = innerBandCol, border = NA)
  segments(xOf(fit), stateY[fit], xOf(fit), obsY, col = coralCol, lwd = userLwd(0.008))
  node <- function(t) c(xOf(t), stateY[t])
  fishX <- xOf(nYear) + fish$dx
  fishY <- stateY[nYear] + fish$z * fanSdY(nYear)
  for (t in 1:(nYear - 2)) processArrow(node(t), node(t + 1), lty = if (t < nFit) "solid" else "22")
  processArrow(node(nYear - 1), c(fishX[1], fishY[1]), gapTo = 0.66 * fish$len[1], lty = "22")
  for (t in 1:(nYear - 1)) {
    polygon(circlePath(xOf(t), stateY[t], nodeR), col = navyCol, border = paperCol,
            lwd = userLwd(0.009), lty = if (t <= nFit) "solid" else "11")
  }
  for (t in fit) {
    polygon(circlePath(xOf(t), obsY[t], obsR), col = coralCol, border = navyCol, lwd = userLwd(0.008))
  }
  for (i in seq_len(nrow(fish))) drawFish(fishX[i], fishY[i], fish$len[i])
  drawBoat(xOf(boatYear), stateY[boatYear] + qnorm(0.975) * fitSdY[boatYear] - 0.022, boatLen, angle = -0.08)
}

drawTitle <- function(y = -0.38, width = 1.15) {
  cex <- width / strwidth("SamJr", cex = 1, font = 2, family = fontFamily)
  x0 <- -width / 2
  text(x0, y, "Sam", adj = c(0, 0), cex = cex, font = 2, family = fontFamily, col = paperCol)
  text(x0 + strwidth("Sam", cex = cex, font = 2, family = fontFamily), y, "Jr", adj = c(0, 0),
       cex = cex, font = 2, family = fontFamily, col = coralCol)
}

## Characters are placed one by one along the bottom arc, tops pointing to the centre
arcText <- function(label, r, height, tracking, col) {
  cex <- height / strheight("S", cex = 1, family = fontFamily)
  chars <- strsplit(label, "")[[1]]
  w <- strwidth(chars, cex = cex, family = fontFamily) + tracking
  theta <- -pi / 2 - sum(w) / (2 * r) + (cumsum(w) - w / 2) / r
  for (i in seq_along(chars)) {
    text(r * cos(theta[i]), r * sin(theta[i]), chars[i], srt = theta[i] * 180 / pi + 90,
         adj = c(0.5, 0), cex = cex, family = fontFamily, col = col)
  }
}

drawSamjrBadge <- function(fish) {
  op <- par(mar = c(0, 0, 0, 0), bg = "transparent", lend = "round", ljoin = "round")
  on.exit(par(op))
  plot.new()
  plot.window(xlim = c(-1, 1), ylim = c(-1, 1), xaxs = "i", yaxs = "i", asp = 1)
  polygon(circlePath(0, 0, 1), col = innerBandCol, border = NA)
  polygon(circlePath(0, 0, 0.95), col = navyCol, border = NA)
  drawModel(fish)
  drawTitle()
  arcText("STATE-SPACE ASSESSMENT", r = 0.86, height = 0.058, tracking = 0.012, col = innerBandCol)
}

writeBadge <- function(fish, name) {
  png(paste0(name, ".png"), width = 1200, height = 1200, res = 600, bg = "transparent", type = "cairo")
  drawSamjrBadge(fish)
  invisible(dev.off())
  cairo_pdf(paste0(name, ".pdf"), width = 2, height = 2, bg = "transparent")
  drawSamjrBadge(fish)
  invisible(dev.off())
}

writeBadge(singleFish, "samjrBadge")
writeBadge(fishSchool, "samjrBadgeSchool")
