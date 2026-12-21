package app.organicmaps;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;

import org.junit.Test;

public class CoordinateInputParserTest
{
  @Test
  public void parsesDecimalLatLon()
  {
    assertArrayEquals(new double[] {47.3769, 8.5417}, CoordinateInputParser.parse("47.3769, 8.5417"), 0.0000001);
    assertArrayEquals(new double[] {-33.8688, 151.2093}, CoordinateInputParser.parse("-33.8688 151.2093"),
                      0.0000001);
  }

  @Test
  public void rejectsInvalidLatLon()
  {
    assertNull(CoordinateInputParser.parse("91, 8"));
    assertNull(CoordinateInputParser.parse("47, 181"));
    assertNull(CoordinateInputParser.parse("not coordinates"));
  }

  @Test
  public void parsesUtmWithMillimeterPrecision()
  {
    CoordinateInputParser.UtmCoordinates utm = CoordinateInputParser.parseUtm("32u 294408.917 5628897.998");
    assertNotNull(utm);
    assertEquals(32, utm.zoneNumber);
    assertEquals('U', utm.zoneLetter);
    assertEquals(294408.917, utm.easting, 0.000001);
    assertEquals(5628897.998, utm.northing, 0.000001);
  }
}
