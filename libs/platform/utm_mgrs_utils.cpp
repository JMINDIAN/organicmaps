#include "platform/utm_mgrs_utils.hpp"

#include "base/math.hpp"
#include "base/string_utils.hpp"

#include <array>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>

namespace utm_mgrs_utils
{
double NormalizeAngle(double value)
{
  return std::remainder(value, 2.0 * math::pi);
}

namespace
{
struct UTMPoint
{
  double easting;
  double northing;
  int zoneNumber;
  char zoneLetter;
};

double constexpr kScale = 0.9996;
double constexpr kWgs84Flattening = 1.0 / 298.257223563;
double constexpr kWgs84EccentricitySquared = kWgs84Flattening * (2.0 - kWgs84Flattening);
double constexpr kWgs84Eccentricity = 0.0818191908426214943348;
double constexpr kEarthEquatorialRadius = 6378137.0;
double constexpr kThirdFlattening = kWgs84Flattening / (2.0 - kWgs84Flattening);
double constexpr kN2 = kThirdFlattening * kThirdFlattening;
double constexpr kN3 = kN2 * kThirdFlattening;
double constexpr kN4 = kN3 * kThirdFlattening;
double constexpr kN5 = kN4 * kThirdFlattening;
double constexpr kN6 = kN5 * kThirdFlattening;
double constexpr kRectifyingRadius =
    kEarthEquatorialRadius / (1.0 + kThirdFlattening) * (1.0 + kN2 / 4.0 + kN4 / 64.0 + kN6 / 256.0);

// Kruger Transverse Mercator series through sixth order.
std::array<double, 6> constexpr kAlpha = {
    kThirdFlattening / 2.0 - 2.0 * kN2 / 3.0 + 5.0 * kN3 / 16.0 + 41.0 * kN4 / 180.0 - 127.0 * kN5 / 288.0 +
        7891.0 * kN6 / 37800.0,
    13.0 * kN2 / 48.0 - 3.0 * kN3 / 5.0 + 557.0 * kN4 / 1440.0 + 281.0 * kN5 / 630.0 - 1983433.0 * kN6 / 1935360.0,
    61.0 * kN3 / 240.0 - 103.0 * kN4 / 140.0 + 15061.0 * kN5 / 26880.0 + 167603.0 * kN6 / 181440.0,
    49561.0 * kN4 / 161280.0 - 179.0 * kN5 / 168.0 + 6601661.0 * kN6 / 7257600.0,
    34729.0 * kN5 / 80640.0 - 3418889.0 * kN6 / 1995840.0,
    212378941.0 * kN6 / 319334400.0};
std::array<double, 6> constexpr kBeta = {
    kThirdFlattening / 2.0 - 2.0 * kN2 / 3.0 + 37.0 * kN3 / 96.0 - kN4 / 360.0 - 81.0 * kN5 / 512.0 +
        96199.0 * kN6 / 604800.0,
    kN2 / 48.0 + kN3 / 15.0 - 437.0 * kN4 / 1440.0 + 46.0 * kN5 / 105.0 - 1118711.0 * kN6 / 3870720.0,
    17.0 * kN3 / 480.0 - 37.0 * kN4 / 840.0 - 209.0 * kN5 / 4480.0 + 5569.0 * kN6 / 90720.0,
    4397.0 * kN4 / 161280.0 - 11.0 * kN5 / 504.0 - 830251.0 * kN6 / 7257600.0,
    4583.0 * kN5 / 161280.0 - 108847.0 * kN6 / 3991680.0,
    20648693.0 * kN6 / 638668800.0};

double TauPrime(double tau)
{
  double const tauRoot = std::hypot(1.0, tau);
  double const sigma = std::sinh(kWgs84Eccentricity * std::atanh(kWgs84Eccentricity * tau / tauRoot));
  return tau * std::hypot(1.0, sigma) - sigma * tauRoot;
}

double TauFromTauPrime(double tauPrime)
{
  double tau = tauPrime / (1.0 - kWgs84EccentricitySquared);
  for (size_t i = 0; i < 5; ++i)
  {
    double const tauRoot = std::hypot(1.0, tau);
    double const tauPrimeRoot = std::hypot(1.0, tauPrime);
    double const derivative = (1.0 - kWgs84EccentricitySquared) * tauRoot * tauPrimeRoot /
                              (1.0 + (1.0 - kWgs84EccentricitySquared) * tau * tau);
    double const correction = (TauPrime(tau) - tauPrime) / derivative;
    tau -= correction;
    if (std::abs(correction) < 1e-14)
      break;
  }
  return tau;
}

int constexpr kInvalidEastingNorthing = -1;

std::string_view constexpr kZoneLetters = "CDEFGHJKLMNPQRSTUVWXX";

std::string_view constexpr kSetOriginColumnLetters = "SAJSAJ";
std::string_view constexpr kSetOriginRowLetters = "FAFAFA";

int LatLonToZoneNumber(double lat, double lon)
{
  if (56.0 <= lat && lat < 64.0 && 3.0 <= lon && lon < 12.0)
    return 32;

  if (72.0 <= lat && lat <= 84.0 and lon >= 0.0)
  {
    if (lon < 9.0)
      return 31;
    if (lon < 21.0)
      return 33;
    if (lon < 33.0)
      return 35;
    if (lon < 42.0)
      return 37;
  }

  return static_cast<int>((lon + 180.0) / 6.0) + 1;
}

char LatitudeToZoneLetter(double lat)
{
  if (-80.0 <= lat && lat <= 84.0)
  {
    auto const index = static_cast<size_t>(lat + 80.0) >> 3;
    ASSERT_LESS(index, kZoneLetters.size(), ());
    return kZoneLetters[index];
  }
  return 0;
}

int ZoneNumberToCentralLon(int zoneNumber)
{
  return (zoneNumber - 1) * 6 - 180 + 3;
}

UTMPoint LatLonToUtm(double lat, double lon)
{
  int const zoneNumber = LatLonToZoneNumber(lat, lon);
  auto const zoneLetter = LatitudeToZoneLetter(lat);
  ASSERT(zoneLetter, (lat));

  double const latRad = math::DegToRad(lat);
  double const lonDelta = NormalizeAngle(math::DegToRad(lon - ZoneNumberToCentralLon(zoneNumber)));
  double const tauPrime = TauPrime(std::tan(latRad));
  double const xiPrime = std::atan2(tauPrime, std::cos(lonDelta));
  double const etaPrime = std::asinh(std::sin(lonDelta) / std::hypot(tauPrime, std::cos(lonDelta)));

  double xi = xiPrime;
  double eta = etaPrime;
  for (size_t i = 0; i < kAlpha.size(); ++i)
  {
    double const order = 2.0 * (i + 1);
    xi += kAlpha[i] * std::sin(order * xiPrime) * std::cosh(order * etaPrime);
    eta += kAlpha[i] * std::cos(order * xiPrime) * std::sinh(order * etaPrime);
  }

  double const easting = kScale * kRectifyingRadius * eta + 500000.0;
  double northing = kScale * kRectifyingRadius * xi;
  if (lat < 0.0)
    northing += 10000000.0;

  return {easting, northing, zoneNumber, zoneLetter};
}

// Generate UTM string from UTM point parameters.
std::string UTMtoStr(UTMPoint const & point)
{
  std::ostringstream out;
  out << point.zoneNumber << point.zoneLetter << ' ' << std::fixed << std::setprecision(3) << point.easting << ' '
      << point.northing;
  return out.str();
}

// Build 2 chars string with MGRS 100k designator.
std::string Get100kId(double easting, double northing, int zoneNumber)
{
  int const set = zoneNumber % kSetOriginColumnLetters.size();
  int const setColumn = easting / 100000;
  int const setRow = static_cast<int>(northing / 100000) % 20;

  int const colOrigin = kSetOriginColumnLetters[set];
  int const rowOrigin = kSetOriginRowLetters[set];

  int colInt = colOrigin + setColumn - 1;
  int rowInt = rowOrigin + setRow;
  bool rollover = false;

  if (colInt > 'Z')
  {
    colInt = colInt - 'Z' + 'A' - 1;
    rollover = true;
  }

  if (colInt == 'I' || (colOrigin < 'I' && colInt > 'I') || ((colInt > 'I' || colOrigin < 'I') && rollover))
    colInt++;
  if (colInt == 'O' || (colOrigin < 'O' && colInt > 'O') || ((colInt > 'O' || colOrigin < 'O') && rollover))
  {
    colInt++;
    if (colInt == 'I')
      colInt++;
  }

  if (colInt > 'Z')
    colInt = colInt - 'Z' + 'A' - 1;

  if (rowInt > 'V')
  {
    rowInt = rowInt - 'V' + 'A' - 1;
    rollover = true;
  }
  else
    rollover = false;

  if (rowInt == 'I' || (rowOrigin < 'I' && rowInt > 'I') || ((rowInt > 'I' || rowOrigin < 'I') && rollover))
    rowInt++;

  if (rowInt == 'O' || (rowOrigin < 'O' && rowInt > 'O') || ((rowInt > 'O' || rowOrigin < 'O') && rollover))
  {
    rowInt++;
    if (rowInt == 'I')
      rowInt++;
  }

  if (rowInt > 'V')
    rowInt = rowInt - 'V' + 'A' - 1;

  return {static_cast<char>(colInt), static_cast<char>(rowInt)};
}

// Convert UTM point parameters to MGRS parameters. Additional 2 char code is deducted.
// Easting and northing parameters are reduced to 5 digits.
std::string UTMtoMgrsStr(UTMPoint const & point, int precision)
{
  if (point.zoneLetter == 'Z')
    return "Latitude limit exceeded";
  auto const eastingStr = strings::to_string_width(static_cast<long>(point.easting), precision + 1);
  auto northingStr = strings::to_string_width(static_cast<long>(point.northing), precision + 1);

  if (northingStr.size() > 6)
    northingStr = northingStr.substr(northingStr.size() - 6);

  return strings::to_string_width(point.zoneNumber, 2) + point.zoneLetter + ' ' +
         Get100kId(point.easting, point.northing, point.zoneNumber) + ' ' + eastingStr.substr(1, precision) + ' ' +
         northingStr.substr(1, precision);
}
}  // namespace

// Convert UTM parameters to lat,lon for WGS 84 ellipsoid.
// If UTM parameters are valid lat and lon references are used to output calculated coordinates.
// Otherwise function returns empty optional.
std::optional<ms::LatLon> UTMtoLatLon(double easting, double northing, int zoneNumber, char zoneLetter)
{
  if (zoneNumber < 1 || zoneNumber > 60)
    return {};

  if (easting < 100000 || easting >= 1000000)
    return {};

  if (northing < 0 || northing > 10000000)
    return {};

  if (zoneLetter < 'C' || zoneLetter > 'X' || zoneLetter == 'I' || zoneLetter == 'O')
    return {};

  bool const northern = (zoneLetter >= 'N');
  double const x = easting - 500000.0;
  double y = northing;

  if (!northern)
    y -= 10000000.0;

  double const xi = y / (kScale * kRectifyingRadius);
  double const eta = x / (kScale * kRectifyingRadius);
  double xiPrime = xi;
  double etaPrime = eta;
  for (size_t i = 0; i < kBeta.size(); ++i)
  {
    double const order = 2.0 * (i + 1);
    xiPrime -= kBeta[i] * std::sin(order * xi) * std::cosh(order * eta);
    etaPrime -= kBeta[i] * std::cos(order * xi) * std::sinh(order * eta);
  }

  double const tauPrime = std::sin(xiPrime) / std::hypot(std::sinh(etaPrime), std::cos(xiPrime));
  double const latitude = std::atan(TauFromTauPrime(tauPrime));
  double const longitude = NormalizeAngle(std::atan2(std::sinh(etaPrime), std::cos(xiPrime)) +
                                          math::DegToRad(static_cast<double>(ZoneNumberToCentralLon(zoneNumber))));

  return ms::LatLon(math::RadToDeg(latitude), math::RadToDeg(longitude));
}

namespace
{
// Given the first letter from a two-letter MGRS 100k zone, and given the
// MGRS table set for the zone number, figure out the easting value that
// should be added to the other, secondary easting value.
int SquareCharToEasting(char e, size_t set)
{
  ASSERT_LESS(set, kSetOriginColumnLetters.size(), ());
  int curCol = kSetOriginColumnLetters[set];
  int eastingValue = 100000;
  bool rewindMarker = false;

  while (curCol != e)
  {
    curCol++;
    if (curCol == 'I')
      curCol++;
    if (curCol == 'O')
      curCol++;
    if (curCol > 'Z')
    {
      if (rewindMarker)
        return kInvalidEastingNorthing;
      curCol = 'A';
      rewindMarker = true;
    }
    eastingValue += 100000;
  }

  return eastingValue;
}

/* Given the second letter from a two-letter MGRS 100k zone, and given the
 * MGRS table set for the zone number, figure out the northing value that
 * should be added to the other, secondary northing value. You have to
 * remember that Northings are determined from the equator, and the vertical
 * cycle of letters mean a 2000000 additional northing meters. This happens
 * approx. every 18 degrees of latitude. This method does *NOT* count any
 * additional northings. You have to figure out how many 2000000 meters need
 * to be added for the zone letter of the MGRS coordinate. */
int SquareCharToNorthing(char n, int set)
{
  if (n > 'V')
    return kInvalidEastingNorthing;

  int curRow = kSetOriginRowLetters[set];
  int northingValue = 0;
  bool rewindMarker = false;

  while (curRow != n)
  {
    curRow++;
    if (curRow == 'I')
      curRow++;
    if (curRow == 'O')
      curRow++;
    if (curRow > 'V')
    {
      if (rewindMarker)  // Making sure that this loop ends even if n has invalid value.
        return kInvalidEastingNorthing;
      curRow = 'A';
      rewindMarker = true;
    }
    northingValue += 100000;
  }

  return northingValue;
}

// Get minimum northing value of a MGRS zone.
int ZoneToMinNorthing(char zoneLetter)
{
  switch (zoneLetter)
  {
  case 'C': return 1100000;
  case 'D': return 2000000;
  case 'E': return 2800000;
  case 'F': return 3700000;
  case 'G': return 4600000;
  case 'H': return 5500000;
  case 'J': return 6400000;
  case 'K': return 7300000;
  case 'L': return 8200000;
  case 'M': return 9100000;
  case 'N': return 0;
  case 'P': return 800000;
  case 'Q': return 1700000;
  case 'R': return 2600000;
  case 'S': return 3500000;
  case 'T': return 4400000;
  case 'U': return 5300000;
  case 'V': return 6200000;
  case 'W': return 7000000;
  case 'X': return 7900000;
  default: return kInvalidEastingNorthing;
  }
}
}  // namespace

// Convert MGRS parameters to UTM parameters and then use UTM to lat,lon conversion.
std::optional<ms::LatLon> MGRStoLatLon(int easting, int northing, int zoneCode, char zoneLetter, char squareCode[2])
{
  // Convert easting and northing according to zone_code and square_code
  if (zoneCode < 1 || zoneCode > 60)
    return {};

  if (zoneLetter <= 'B' || zoneLetter >= 'Y' || zoneLetter == 'I' || zoneLetter == 'O')
    return {};

  int const set = zoneCode % kSetOriginColumnLetters.size();

  auto const char1 = squareCode[0];
  auto const char2 = squareCode[1];

  if (char1 < 'A' || char2 < 'A' || char1 > 'Z' || char2 > 'Z' || char1 == 'I' || char2 == 'I' || char1 == 'O' ||
      char2 == 'O')
    return {};

  int const east100k = SquareCharToEasting(char1, set);
  if (east100k == kInvalidEastingNorthing)
    return {};

  int north100k = SquareCharToNorthing(char2, set);
  if (north100k == kInvalidEastingNorthing)
    return {};

  int const minNorthing = ZoneToMinNorthing(zoneLetter);
  if (minNorthing == kInvalidEastingNorthing)
    return {};

  while (north100k < minNorthing)
    north100k += 2000000;

  easting += east100k;
  northing += north100k;

  return UTMtoLatLon(easting, northing, zoneCode, zoneLetter);
}

// Convert lat,lon for WGS84 ellipsoid to MGRS string.
std::string FormatMGRS(double lat, double lon, int precision)
{
  if (precision > 5)
    precision = 5;
  else if (precision < 1)
    precision = 1;

  if (lat <= -80 || lat > 84)
    return {};  // Latitude limit exceeded.
  if (lon <= -180 || lon > 180)
    return {};  // Longitude limit exceeded.

  UTMPoint mgrsp = LatLonToUtm(lat, lon);

  // Need to set the right letter for the latitude.
  auto const zoneLetter = LatitudeToZoneLetter(lat);
  ASSERT(zoneLetter, (lat));
  mgrsp.zoneLetter = zoneLetter;
  return UTMtoMgrsStr(mgrsp, precision);
}

// Convert lat,lon for WGS84 ellipsoid to UTM string.
std::string FormatUTM(double lat, double lon)
{
  if (lat <= -80 || lat > 84)
    return {};  // Latitude limit exceeded.
  if (lon <= -180 || lon > 180)
    return {};  // Longitude limit exceeded.

  return UTMtoStr(LatLonToUtm(lat, lon));
}

}  // namespace utm_mgrs_utils
