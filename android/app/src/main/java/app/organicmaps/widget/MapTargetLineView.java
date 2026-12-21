package app.organicmaps.widget;

import android.content.Context;
import android.graphics.Canvas;
import android.graphics.Paint;
import android.location.Location;
import android.util.AttributeSet;
import android.view.View;
import androidx.annotation.Nullable;
import app.organicmaps.sdk.Framework;

public final class MapTargetLineView extends View
{
  private final Paint mPaint = new Paint(Paint.ANTI_ALIAS_FLAG);
  @Nullable
  private Location mOrigin;
  private double mTargetLat;
  private double mTargetLon;

  public MapTargetLineView(Context context, @Nullable AttributeSet attrs)
  {
    super(context, attrs);
    mPaint.setColor(0xFF1976D2);
    mPaint.setStrokeWidth(2.0f * getResources().getDisplayMetrics().density);
  }

  public void setMeasurement(@Nullable Location origin, double targetLat, double targetLon)
  {
    mOrigin = origin == null ? null : new Location(origin);
    mTargetLat = targetLat;
    mTargetLon = targetLon;
    invalidate();
  }

  @Override
  protected void onDraw(Canvas canvas)
  {
    super.onDraw(canvas);
    if (mOrigin == null || !app.organicmaps.sdk.Map.isEngineCreated())
      return;

    double[] start = Framework.nativeGetScreenPointFromLatLon(mOrigin.getLatitude(), mOrigin.getLongitude());
    double[] end = Framework.nativeGetScreenPointFromLatLon(mTargetLat, mTargetLon);
    if (start != null && end != null)
      canvas.drawLine((float) start[0], (float) start[1], (float) end[0], (float) end[1], mPaint);
  }
}
