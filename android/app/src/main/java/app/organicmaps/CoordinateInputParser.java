package app.organicmaps;

import androidx.annotation.Nullable;
import app.organicmaps.sdk.Framework;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

final class CoordinateInputParser
{
  private static final Pattern LAT_LON =
      Pattern.compile("^\\s*([+-]?(?:\\d+(?:\\.\\d*)?|\\.\\d+))\\s*[, ]\\s*([+-]?(?:\\d+(?:\\.\\d*)?|\\.\\d+))\\s*$");
  private static final Pattern UTM =
      Pattern.compile("^\\s*(\\d{1,2})\\s*([C-HJ-NP-X])\\s+(\\d+(?:\\.\\d+)?)\\s+(\\d+(?:\\.\\d+)?)\\s*$",
                      Pattern.CASE_INSENSITIVE);

  private CoordinateInputParser() {}

  @Nullable
  static double[] parse(@Nullable String input)
  {
    if (input == null)
      return null;

    Matcher latLon = LAT_LON.matcher(input);
    if (latLon.matches())
    {
      double lat = Double.parseDouble(latLon.group(1));
      double lon = Double.parseDouble(latLon.group(2));
      if (isValidLatLon(lat, lon))
        return new double[] {lat, lon};
      return null;
    }

    UtmCoordinates utm = parseUtm(input);
    if (utm == null)
      return null;

    return Framework.nativeUtmToLatLon(utm.easting, utm.northing, utm.zoneNumber, utm.zoneLetter);
  }

  @Nullable
  static UtmCoordinates parseUtm(@Nullable String input)
  {
    if (input == null)
      return null;
    Matcher utm = UTM.matcher(input);
    if (!utm.matches())
      return null;
    return new UtmCoordinates(Integer.parseInt(utm.group(1)), utm.group(2).toUpperCase().charAt(0),
                              Double.parseDouble(utm.group(3)), Double.parseDouble(utm.group(4)));
  }

  private static boolean isValidLatLon(double lat, double lon)
  {
    return Double.isFinite(lat) && Double.isFinite(lon) && lat >= -85.05112878 && lat <= 85.05112878 && lon >= -180
           && lon <= 180;
  }

  static final class UtmCoordinates
  {
    final int zoneNumber;
    final char zoneLetter;
    final double easting;
    final double northing;

    UtmCoordinates(int zoneNumber, char zoneLetter, double easting, double northing)
    {
      this.zoneNumber = zoneNumber;
      this.zoneLetter = zoneLetter;
      this.easting = easting;
      this.northing = northing;
    }
  }
}
