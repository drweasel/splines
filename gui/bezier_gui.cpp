// Small interactive editor for BezierPolyLine using Dear ImGui + GLFW +
// OpenGL3. It is built only when BUILD_GUI is enabled.
#define GLFW_INCLUDE_NONE
#ifndef GL_SILENCE_DEPRECATION
#    define GL_SILENCE_DEPRECATION
#endif

#if defined(__APPLE__)
#    include <OpenGL/gl3.h>
#else
#    include <GL/gl.h>
#endif

#include "imgui.h"
#include "imgui_impl_glfw.h"
#include "imgui_impl_opengl3.h"

#include <GLFW/glfw3.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "BezierCurve.h"
#include "BezierPolyLine.h"
#include "NaturalSpline.h"
#include "Vector.h"

namespace
{

using Vec2 = Vector< double, 2 >;

struct Handle
{
    enum Type
    {
        None,
        Node,
        LeftCtrl,
        RightCtrl
    };

    Type type = None;
    int index = -1;
};

struct FitDemo
{
    int samples = 120;
    float noise = 0.08f;
    int degree = 3;
    int continuity = 1;
    int max_segments = 15;
    bool periodic = false;
    bool fitted = false;

    std::vector< double > xs;
    std::vector< double > ys;
    std::vector< double > curve_x;
    std::vector< double > curve_y;

    NaturalSpline< double > spline;
    int segments = 0;
    double mse = 0.;
    std::string status = "Not fitted yet.";
};

enum class Mode
{
    Editor,
    Demo
};

constexpr double kPi = 3.14159265358979323846;

double
groundTruth(double x)
{
    return std::cos(2. * x + 0.3) + std::sin(x - 0.2);
}

// Deterministic, smooth pseudo-noise so the demo is reproducible.
double
pseudoNoise(double x)
{
    return 0.7 * std::sin(17. * x) + 0.3 * std::cos(31. * x);
}

struct App
{
    BezierPolyLine< double > poly;
    Handle handle;
    int segment = 0;
    float subdiv_t = 0.5f;

    // View transform: screen = canvas_origin + pan + (x, -y) * scale.
    float scale = 50.f;
    ImVec2 pan = ImVec2(0.f, 0.f);
    bool view_ready = false;
    bool fit_requested = true;

    bool dragging = false;
    bool mouse_inside = false;
    ImVec2 mouse_world = ImVec2(0.f, 0.f);
    std::string status;

    FitDemo demo;
    Mode mode = Mode::Editor;
    bool start_on_demo = false;
    bool demo_selected = false;
    bool switch_to_editor = false;

    App()
    {
        reset();
        generateData();
    }

    void reset()
    {
        poly = BezierPolyLine< double >();
        poly.Append({ 0., 0. }, false);
        poly.Append({ 4., 3. }, false);
        poly.Append({ 8., 0. }, false);
        poly.MakeNodeSmooth(1);

        handle = Handle();
        segment = 0;
        subdiv_t = 0.5f;
        view_ready = false;
        fit_requested = true;
        dragging = false;
        status = "Ready.";
    }

    void fitView(const ImVec2& canvas_size)
    {
        if (poly.GetNumNodes() == 0)
            return;

        double min_x = 0., max_x = 0., min_y = 0., max_y = 0.;
        bool first = true;
        auto include = [&](const Vec2& p)
        {
            if (first)
            {
                min_x = max_x = p[0];
                min_y = max_y = p[1];
                first = false;
            }
            else
            {
                min_x = std::min(min_x, p[0]);
                max_x = std::max(max_x, p[0]);
                min_y = std::min(min_y, p[1]);
                max_y = std::max(max_y, p[1]);
            }
        };

        const int n = int(poly.GetNumNodes());
        for (int k = 0; k < n; ++k)
            include(poly.Get(k));
        for (int k = 1; k < n; ++k)
            include(poly.GetLeftCtrl(k));
        for (int k = 0; k + 1 < n; ++k)
            include(poly.GetRightCtrl(k));

        setView(min_x, max_x, min_y, max_y, canvas_size);
    }

    void setView(
      double min_x,
      double max_x,
      double min_y,
      double max_y,
      const ImVec2& canvas_size)
    {
        const float margin = 50.f;
        const float bw = float(std::max(1e-9, max_x - min_x));
        const float bh = float(std::max(1e-9, max_y - min_y));
        const float sx = (canvas_size.x - 2.f * margin) / bw;
        const float sy = (canvas_size.y - 2.f * margin) / bh;

        scale = std::max(1e-3f, std::min(sx, sy));
        scale = std::min(scale, 1e5f);

        const double cx = 0.5 * (min_x + max_x);
        const double cy = 0.5 * (min_y + max_y);
        pan = ImVec2(
          canvas_size.x * 0.5f - float(cx) * scale,
          canvas_size.y * 0.5f + float(cy) * scale);
    }

    void fitDemoView(const ImVec2& canvas_size)
    {
        if (demo.xs.empty())
            return;

        double min_x = demo.xs.front();
        double max_x = demo.xs.front();
        double min_y = demo.ys.front();
        double max_y = demo.ys.front();
        for (std::size_t k = 1; k < demo.xs.size(); ++k)
        {
            min_x = std::min(min_x, demo.xs[k]);
            max_x = std::max(max_x, demo.xs[k]);
            min_y = std::min(min_y, demo.ys[k]);
            max_y = std::max(max_y, demo.ys[k]);
        }

        // Include the ground-truth range so the reference curve is visible.
        for (double x : { 0., kPi, 2. * kPi })
        {
            min_y = std::min(min_y, groundTruth(x));
            max_y = std::max(max_y, groundTruth(x));
        }

        setView(min_x, max_x, min_y, max_y, canvas_size);
    }

    ImVec2 toScreen(const ImVec2& canvas_pos, const Vec2& p) const
    {
        return ImVec2(
          canvas_pos.x + pan.x + float(p[0]) * scale,
          canvas_pos.y + pan.y - float(p[1]) * scale);
    }

    Vec2 toWorld(const ImVec2& canvas_pos, const ImVec2& s) const
    {
        return Vec2(
          (s.x - canvas_pos.x - pan.x) / scale,
          (canvas_pos.y + pan.y - s.y) / scale);
    }

    void drawGridAndAxes(const ImVec2& canvas_pos, const ImVec2& canvas_size)
    {
        const ImVec2 canvas_max(
          canvas_pos.x + canvas_size.x, canvas_pos.y + canvas_size.y);
        ImDrawList* dl = ImGui::GetWindowDrawList();
        dl->AddRectFilled(canvas_pos, canvas_max, IM_COL32(24, 24, 28, 255));

        const Vec2 corner_a = toWorld(canvas_pos, canvas_pos);
        const Vec2 corner_b = toWorld(canvas_pos, canvas_max);
        const double min_x = std::min(corner_a[0], corner_b[0]);
        const double max_x = std::max(corner_a[0], corner_b[0]);
        const double min_y = std::min(corner_a[1], corner_b[1]);
        const double max_y = std::max(corner_a[1], corner_b[1]);

        const double spacing = 60.0 / double(scale);
        double step = std::pow(10.0, std::floor(std::log10(spacing)));
        if (step * double(scale) < 30.0)
            step *= 5.0;

        const ImU32 grid_color = IM_COL32(48, 48, 56, 255);
        int guard = 0;
        for (double x = std::floor(min_x / step) * step;
             x <= max_x && guard < 1000;
             x += step, ++guard)
        {
            dl->AddLine(
              toScreen(canvas_pos, Vec2(x, min_y)),
              toScreen(canvas_pos, Vec2(x, max_y)),
              grid_color);
        }
        guard = 0;
        for (double y = std::floor(min_y / step) * step;
             y <= max_y && guard < 1000;
             y += step, ++guard)
        {
            dl->AddLine(
              toScreen(canvas_pos, Vec2(min_x, y)),
              toScreen(canvas_pos, Vec2(max_x, y)),
              grid_color);
        }

        const ImU32 axis_color = IM_COL32(90, 90, 100, 255);
        if (min_y <= 0. && max_y >= 0.)
            dl->AddLine(
              toScreen(canvas_pos, Vec2(min_x, 0.)),
              toScreen(canvas_pos, Vec2(max_x, 0.)),
              axis_color);
        if (min_x <= 0. && max_x >= 0.)
            dl->AddLine(
              toScreen(canvas_pos, Vec2(0., min_y)),
              toScreen(canvas_pos, Vec2(0., max_y)),
              axis_color);
    }

    Handle pick(const ImVec2& canvas_pos, const ImVec2& mouse) const
    {
        Handle best;
        float best_d2 = 11.f * 11.f;

        auto consider = [&](Handle::Type type, int index, const Vec2& p)
        {
            const ImVec2 s = toScreen(canvas_pos, p);
            const float dx = s.x - mouse.x;
            const float dy = s.y - mouse.y;
            const float d2 = dx * dx + dy * dy;
            if (d2 <= best_d2)
            {
                best_d2 = d2;
                best.type = type;
                best.index = index;
            }
        };

        const int n = int(poly.GetNumNodes());
        for (int k = 0; k < n; ++k)
            consider(Handle::Node, k, poly.Get(k));
        for (int k = 1; k < n; ++k)
            consider(Handle::LeftCtrl, k, poly.GetLeftCtrl(k));
        for (int k = 0; k + 1 < n; ++k)
            consider(Handle::RightCtrl, k, poly.GetRightCtrl(k));

        return best;
    }

    template< typename F >
    void safe(F&& f)
    {
        try
        {
            f();
        }
        catch (const std::exception& e)
        {
            status = e.what();
        }
    }

    void generateData()
    {
        const int n = std::max(20, demo.samples);
        demo.xs.resize(std::size_t(n));
        demo.ys.resize(std::size_t(n));
        for (int k = 0; k < n; ++k)
        {
            const double x = 2. * kPi * double(k) / double(n - 1);
            demo.xs[std::size_t(k)] = x;
            demo.ys[std::size_t(k)] =
              groundTruth(x) + double(demo.noise) * pseudoNoise(x);
        }
        demo.fitted = false;
        demo.status = "Data regenerated.";
        demo.curve_x.clear();
        demo.curve_y.clear();
        fit_requested = true;
        view_ready = false;
    }

    void runFit()
    {
        if (demo.xs.size() < 4)
        {
            demo.status = "Not enough samples.";
            demo.fitted = true;
            return;
        }

        demo.curve_x.clear();
        demo.curve_y.clear();

        try
        {
            demo.spline = NaturalSpline< double >::CrossValidatedFit(
              demo.xs.data(),
              demo.ys.data(),
              static_cast< unsigned int >(demo.xs.size()),
              static_cast< unsigned int >(std::max(0, demo.continuity)),
              static_cast< unsigned int >(std::clamp(demo.degree, 1, 3)),
              demo.periodic,
              static_cast< unsigned int >(std::max(1, demo.max_segments)));

            if (!demo.spline)
            {
                demo.spline = NaturalSpline< double >();
                demo.segments = 0;
                demo.mse = 0.;
                demo.fitted = true;
                demo.status = "Fit failed (try more samples or segments).";
                return;
            }

            demo.segments = int(demo.spline.GetNumSegments());

            demo.curve_x.clear();
            demo.curve_y.clear();
            double sum = 0.;
            int count = 0;
            for (double t : Lerp< double >(0., 2. * kPi, 401))
            {
                const double v = demo.spline(t);
                demo.curve_x.push_back(t);
                demo.curve_y.push_back(v);
                const double e = v - groundTruth(t);
                sum += e * e;
                ++count;
            }
            demo.mse = count > 0 ? sum / double(count) : 0.;
            demo.fitted = true;
            demo.status = "Fit computed.";
            fit_requested = true;
            view_ready = false;
        }
        catch (const std::exception& e)
        {
            demo.fitted = true;
            demo.status = e.what();
        }
    }

    void drawEditorCanvas()
    {
        const ImVec2 canvas_pos = ImGui::GetCursorScreenPos();
        ImVec2 canvas_size = ImGui::GetContentRegionAvail();
        canvas_size.x = std::max(canvas_size.x, 1.f);
        canvas_size.y = std::max(canvas_size.y, 1.f);

        if (fit_requested || !view_ready)
        {
            fitView(canvas_size);
            fit_requested = false;
            view_ready = true;
        }

        ImGui::InvisibleButton(
          "##canvas",
          canvas_size,
          ImGuiButtonFlags_MouseButtonLeft | ImGuiButtonFlags_MouseButtonRight |
            ImGuiButtonFlags_MouseButtonMiddle);

        const bool hovered = ImGui::IsItemHovered();
        ImGuiIO& io = ImGui::GetIO();
        const ImVec2 mouse = io.MousePos;
        mouse_inside = hovered;

        // Pan with the middle or right mouse button.
        if (
          hovered && (ImGui::IsMouseDragging(ImGuiMouseButton_Middle) ||
                      ImGui::IsMouseDragging(ImGuiMouseButton_Right)))
        {
            pan.x += io.MouseDelta.x;
            pan.y += io.MouseDelta.y;
        }

        // Zoom around the mouse cursor.
        if (hovered && io.MouseWheel != 0.f)
        {
            const Vec2 before = toWorld(canvas_pos, mouse);
            scale =
              std::clamp(scale * std::pow(1.15f, io.MouseWheel), 1e-3f, 1e6f);
            pan.x = mouse.x - canvas_pos.x - float(before[0]) * scale;
            pan.y = mouse.y - canvas_pos.y + float(before[1]) * scale;
        }

        // Selection, dragging and inserting nodes.
        if (hovered && ImGui::IsMouseClicked(ImGuiMouseButton_Left))
        {
            const Handle picked = pick(canvas_pos, mouse);
            if (picked.type != Handle::None)
            {
                handle = picked;
                dragging = true;
            }
            else
            {
                handle = Handle();

                if (
                  ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left) &&
                  poly.GetNumSegments() > 0)
                {
                    const Vec2 world = toWorld(canvas_pos, mouse);
                    safe(
                      [&]
                      {
                          BezierCurve< double > curve(poly);
                          const double t = curve.ProjectOn(
                            std::array< double, 2 >{ { world[0], world[1] } });
                          const int seg = std::clamp(
                            int(t), 0, int(poly.GetNumSegments()) - 1);
                          const double local = t - double(seg);
                          if (local > 1e-4 && local < 1. - 1e-4)
                          {
                              if (poly.Subdivide(std::size_t(seg), local))
                                  status = "Inserted node.";
                              else
                                  status = "Could not insert node.";
                          }
                      });
                }
            }
        }

        if (dragging && ImGui::IsMouseDown(ImGuiMouseButton_Left))
        {
            const Vec2 world = toWorld(canvas_pos, mouse);
            const Handle h = handle;
            safe(
              [&]
              {
                  switch (h.type)
                  {
                  case Handle::Node:
                      poly.MoveNodeTo(std::size_t(h.index), world);
                      break;
                  case Handle::LeftCtrl:
                      poly.MoveLeftCtrlTo(std::size_t(h.index), world);
                      break;
                  case Handle::RightCtrl:
                      poly.MoveRightCtrlTo(std::size_t(h.index), world);
                      break;
                  default:
                      break;
                  }
              });
        }
        if (!ImGui::IsMouseDown(ImGuiMouseButton_Left))
            dragging = false;

        if (hovered)
        {
            const Vec2 world = toWorld(canvas_pos, mouse);
            mouse_world = ImVec2(float(world[0]), float(world[1]));
        }

        // Drawing.
        ImDrawList* dl = ImGui::GetWindowDrawList();
        const ImVec2 canvas_max(
          canvas_pos.x + canvas_size.x, canvas_pos.y + canvas_size.y);
        dl->PushClipRect(canvas_pos, canvas_max, true);
        drawGridAndAxes(canvas_pos, canvas_size);

        // Control polygon and cubic Bezier segments.
        const ImU32 curve_color = IM_COL32(80, 170, 255, 255);
        const ImU32 polygon_color = IM_COL32(150, 150, 160, 220);
        const ImU32 faint_color = IM_COL32(90, 90, 100, 160);

        const int n = int(poly.GetNumNodes());
        for (int s = 0; s + 1 < n; ++s)
        {
            const Vec2 p0 = poly.Get(s);
            const Vec2 p1 = poly.GetRightCtrl(s);
            const Vec2 p2 = poly.GetLeftCtrl(s + 1);
            const Vec2 p3 = poly.Get(s + 1);

            const ImVec2 q0 = toScreen(canvas_pos, p0);
            const ImVec2 q1 = toScreen(canvas_pos, p1);
            const ImVec2 q2 = toScreen(canvas_pos, p2);
            const ImVec2 q3 = toScreen(canvas_pos, p3);

            dl->AddLine(q0, q1, polygon_color, 1.5f);
            dl->AddLine(q1, q2, faint_color, 1.f);
            dl->AddLine(q2, q3, polygon_color, 1.5f);
            dl->AddBezierCubic(q0, q1, q2, q3, curve_color, 2.5f);
        }

        const ImU32 node_color = IM_COL32(120, 220, 120, 255);
        const ImU32 ctrl_color = IM_COL32(240, 170, 60, 255);
        const ImU32 selected_color = IM_COL32(255, 80, 80, 255);

        for (int k = 0; k < n; ++k)
            dl->AddCircleFilled(
              toScreen(canvas_pos, poly.Get(k)), 5.f, node_color);

        for (int k = 1; k < n; ++k)
        {
            const ImVec2 c = toScreen(canvas_pos, poly.GetLeftCtrl(k));
            dl->AddRectFilled(
              ImVec2(c.x - 4.f, c.y - 4.f),
              ImVec2(c.x + 4.f, c.y + 4.f),
              ctrl_color);
        }
        for (int k = 0; k + 1 < n; ++k)
        {
            const ImVec2 c = toScreen(canvas_pos, poly.GetRightCtrl(k));
            dl->AddRectFilled(
              ImVec2(c.x - 4.f, c.y - 4.f),
              ImVec2(c.x + 4.f, c.y + 4.f),
              ctrl_color);
        }

        if (handle.type == Handle::Node && handle.index < n)
        {
            const ImVec2 s = toScreen(canvas_pos, poly.Get(handle.index));
            dl->AddCircle(s, 8.f, selected_color, 0, 2.f);
        }
        else if (
          handle.type == Handle::LeftCtrl && handle.index > 0 &&
          handle.index < n)
        {
            const ImVec2 c =
              toScreen(canvas_pos, poly.GetLeftCtrl(handle.index));
            dl->AddRect(
              ImVec2(c.x - 6.f, c.y - 6.f),
              ImVec2(c.x + 6.f, c.y + 6.f),
              selected_color,
              0.f,
              0,
              2.f);
        }
        else if (
          handle.type == Handle::RightCtrl && handle.index >= 0 &&
          handle.index + 1 < n)
        {
            const ImVec2 c =
              toScreen(canvas_pos, poly.GetRightCtrl(handle.index));
            dl->AddRect(
              ImVec2(c.x - 6.f, c.y - 6.f),
              ImVec2(c.x + 6.f, c.y + 6.f),
              selected_color,
              0.f,
              0,
              2.f);
        }

        dl->PopClipRect();
    }

    void drawEditorPanel()
    {
        ImGui::TextUnformatted("BezierPolyLine editor");
        ImGui::Text(
          "nodes: %d   segments: %d",
          int(poly.GetNumNodes()),
          int(poly.GetNumSegments()));

        if (ImGui::Button("Fit view"))
            fit_requested = true;
        ImGui::SameLine();
        if (ImGui::Button("Reset"))
            reset();

        ImGui::Separator();
        ImGui::TextUnformatted("Selection");
        if (handle.type == Handle::None)
        {
            ImGui::TextDisabled("none");
        }
        else
        {
            const char* type_name = "?";
            switch (handle.type)
            {
            case Handle::Node:
                type_name = "node";
                break;
            case Handle::LeftCtrl:
                type_name = "left control";
                break;
            case Handle::RightCtrl:
                type_name = "right control";
                break;
            default:
                break;
            }
            ImGui::Text("%s %d", type_name, handle.index);

            if (handle.type == Handle::Node)
            {
                const int k = handle.index;
                if (ImGui::Button("Smooth"))
                {
                    safe(
                      [&]
                      {
                          poly.MakeNodeSmooth(std::size_t(k));
                          status = "Node smoothed.";
                      });
                }
                ImGui::SameLine();
                if (ImGui::Button("Sharp"))
                {
                    safe(
                      [&]
                      {
                          poly.MakeNodeSharp(std::size_t(k));
                          status = "Node sharpened.";
                      });
                }
                ImGui::SameLine();
                if (ImGui::Button("Symmetric"))
                {
                    safe(
                      [&]
                      {
                          poly.MakeNodeSymmetric(std::size_t(k));
                          status = "Node made symmetric.";
                      });
                }
                if (ImGui::Button("Delete node"))
                {
                    safe(
                      [&]
                      {
                          poly.Delete(std::size_t(k));
                          handle = Handle();
                          status = "Node deleted.";
                      });
                }
            }
        }

        ImGui::Separator();
        ImGui::TextUnformatted("Segment");
        const int segments = int(poly.GetNumSegments());
        if (segments <= 0)
        {
            ImGui::TextDisabled("Need at least two nodes.");
        }
        else
        {
            segment = std::clamp(segment, 0, segments - 1);
            ImGui::SliderInt("segment", &segment, 0, segments - 1);
            ImGui::SliderFloat("t", &subdiv_t, 0.01f, 0.99f);

            if (ImGui::Button("Subdivide"))
            {
                safe(
                  [&]
                  {
                      if (
                        poly.Subdivide(std::size_t(segment), double(subdiv_t)))
                      {
                          handle = Handle();
                          status = "Segment subdivided.";
                      }
                      else
                          status = "Subdivide failed.";
                  });
            }
            ImGui::SameLine();
            if (ImGui::Button("Straight"))
            {
                safe(
                  [&]
                  {
                      poly.MakeSegmentStraight(std::size_t(segment));
                      status = "Segment straightened.";
                  });
            }
            ImGui::SameLine();
            if (ImGui::Button("Smooth segment"))
            {
                safe(
                  [&]
                  {
                      poly.MakeSegmentSmooth(std::size_t(segment));
                      status = "Segment smoothed.";
                  });
            }
        }

        ImGui::Separator();
        if (mouse_inside)
        {
            ImGui::Text("mouse: (%.3f, %.3f)", mouse_world.x, mouse_world.y);
            if (segments > 0)
            {
                double t = 0.;
                try
                {
                    BezierCurve< double > curve(poly);
                    t = curve.ProjectOn(
                      std::array< double, 2 >{
                        { mouse_world.x, mouse_world.y } });
                }
                catch (...)
                {
                }
                ImGui::Text("nearest t: %.4f", t);
            }
        }
        else
        {
            ImGui::TextDisabled("mouse: outside canvas");
        }

        ImGui::Separator();
        ImGui::TextWrapped("%s", status.c_str());
        ImGui::TextDisabled(
          "Drag handles. Double-click the canvas to insert a node.\n"
          "Wheel = zoom, middle/right drag = pan.");
    }

    void drawDemoCanvas()
    {
        const ImVec2 canvas_pos = ImGui::GetCursorScreenPos();
        ImVec2 canvas_size = ImGui::GetContentRegionAvail();
        canvas_size.x = std::max(canvas_size.x, 1.f);
        canvas_size.y = std::max(canvas_size.y, 1.f);

        if (fit_requested || !view_ready)
        {
            fitDemoView(canvas_size);
            fit_requested = false;
            view_ready = true;
        }

        ImGui::InvisibleButton(
          "##demo_canvas",
          canvas_size,
          ImGuiButtonFlags_MouseButtonRight |
            ImGuiButtonFlags_MouseButtonMiddle);

        const bool hovered = ImGui::IsItemHovered();
        ImGuiIO& io = ImGui::GetIO();
        const ImVec2 mouse = io.MousePos;
        mouse_inside = hovered;

        if (
          hovered && (ImGui::IsMouseDragging(ImGuiMouseButton_Middle) ||
                      ImGui::IsMouseDragging(ImGuiMouseButton_Right)))
        {
            pan.x += io.MouseDelta.x;
            pan.y += io.MouseDelta.y;
        }
        if (hovered && io.MouseWheel != 0.f)
        {
            const Vec2 before = toWorld(canvas_pos, mouse);
            scale =
              std::clamp(scale * std::pow(1.15f, io.MouseWheel), 1e-3f, 1e6f);
            pan.x = mouse.x - canvas_pos.x - float(before[0]) * scale;
            pan.y = mouse.y - canvas_pos.y + float(before[1]) * scale;
        }
        if (hovered)
        {
            const Vec2 world = toWorld(canvas_pos, mouse);
            mouse_world = ImVec2(float(world[0]), float(world[1]));
        }

        ImDrawList* dl = ImGui::GetWindowDrawList();
        const ImVec2 canvas_max(
          canvas_pos.x + canvas_size.x, canvas_pos.y + canvas_size.y);
        dl->PushClipRect(canvas_pos, canvas_max, true);
        drawGridAndAxes(canvas_pos, canvas_size);

        // Ground truth.
        std::vector< ImVec2 > truth_points;
        truth_points.reserve(401);
        for (double x : Lerp< double >(0., 2. * kPi, 401))
            truth_points.push_back(
              toScreen(canvas_pos, Vec2(x, groundTruth(x))));
        dl->AddPolyline(
          truth_points.data(),
          int(truth_points.size()),
          IM_COL32(130, 130, 140, 200),
          0,
          1.5f);

        // Samples.
        const ImU32 sample_color = IM_COL32(240, 200, 100, 230);
        for (std::size_t k = 0; k < demo.xs.size(); ++k)
            dl->AddCircleFilled(
              toScreen(canvas_pos, Vec2(demo.xs[k], demo.ys[k])),
              2.5f,
              sample_color);

        // Fitted spline and segment boundaries.
        if (!demo.curve_x.empty())
        {
            std::vector< ImVec2 > curve_points;
            curve_points.reserve(demo.curve_x.size());
            for (std::size_t k = 0; k < demo.curve_x.size(); ++k)
                curve_points.push_back(
                  toScreen(canvas_pos, Vec2(demo.curve_x[k], demo.curve_y[k])));
            dl->AddPolyline(
              curve_points.data(),
              int(curve_points.size()),
              IM_COL32(80, 170, 255, 255),
              0,
              2.5f);

            const Vec2 corner_a = toWorld(canvas_pos, canvas_pos);
            const Vec2 corner_b = toWorld(canvas_pos, canvas_max);
            const double min_y = std::min(corner_a[1], corner_b[1]);
            const double max_y = std::max(corner_a[1], corner_b[1]);

            for (int s = 0; s <= demo.segments; ++s)
            {
                const double x = demo.spline.GetAbscissa(unsigned(s));
                dl->AddLine(
                  toScreen(canvas_pos, Vec2(x, min_y)),
                  toScreen(canvas_pos, Vec2(x, max_y)),
                  IM_COL32(80, 170, 255, 60));
            }
        }

        dl->PopClipRect();
    }

    void drawDemoPanel()
    {
        ImGui::TextUnformatted("NaturalSpline::CrossValidatedFit");
        ImGui::TextWrapped(
          "Fits cos(2x + 0.3) + sin(x - 0.2) on [0, 2*pi] with deterministic "
          "noise.");

        bool changed = false;
        changed |= ImGui::SliderInt("samples", &demo.samples, 20, 300);
        changed |= ImGui::SliderFloat("noise", &demo.noise, 0.f, 0.3f);
        changed |= ImGui::SliderInt("degree", &demo.degree, 1, 3);
        demo.continuity = std::min(demo.continuity, demo.degree);
        changed |=
          ImGui::SliderInt("continuity", &demo.continuity, 0, demo.degree);
        changed |= ImGui::SliderInt("max segments", &demo.max_segments, 1, 30);
        changed |= ImGui::Checkbox("periodic", &demo.periodic);

        if (changed)
        {
            demo.fitted = false;
            generateData();
        }

        if (ImGui::Button("Run fit"))
            runFit();
        ImGui::SameLine();
        if (ImGui::Button("Fit view"))
        {
            fit_requested = true;
            view_ready = false;
        }

        const bool can_convert = demo.fitted && bool(demo.spline);
        if (!can_convert)
            ImGui::BeginDisabled();
        if (ImGui::Button("Send to Bezier editor"))
        {
            safe(
              [&]
              {
                  poly = BezierPolyLine< double >(demo.spline);
                  handle = Handle();
                  segment = 0;
                  switch_to_editor = true;
                  status = "Loaded fitted spline into the Bezier editor.";
              });
        }
        if (!can_convert)
            ImGui::EndDisabled();

        ImGui::Separator();
        ImGui::Text("segments: %d", demo.segments);
        ImGui::Text("MSE: %.6f", demo.mse);
        ImGui::TextWrapped("status: %s", demo.status.c_str());

        ImGui::Separator();
        ImGui::TextDisabled(
          "Dots: samples, gray: ground truth, blue: fitted spline.");

        // Re-run automatically once the user stops dragging a slider.
        if (!demo.fitted && !ImGui::IsAnyItemActive())
            runFit();
    }

    void drawEditor()
    {
        const ImVec2 avail = ImGui::GetContentRegionAvail();
        const float panel_width = 330.f;
        const float canvas_width = std::max(200.f, avail.x - panel_width - 8.f);

        ImGui::BeginChild(
          "##editor_canvas_child",
          ImVec2(canvas_width, avail.y),
          ImGuiChildFlags_None);
        drawEditorCanvas();
        ImGui::EndChild();

        ImGui::SameLine();

        ImGui::BeginChild(
          "##editor_panel_child",
          ImVec2(panel_width, avail.y),
          ImGuiChildFlags_None);
        drawEditorPanel();
        ImGui::EndChild();
    }

    void drawDemo()
    {
        const ImVec2 avail = ImGui::GetContentRegionAvail();
        const float panel_width = 330.f;
        const float canvas_width = std::max(200.f, avail.x - panel_width - 8.f);

        ImGui::BeginChild(
          "##demo_canvas_child",
          ImVec2(canvas_width, avail.y),
          ImGuiChildFlags_None);
        drawDemoCanvas();
        ImGui::EndChild();

        ImGui::SameLine();

        ImGui::BeginChild(
          "##demo_panel_child",
          ImVec2(panel_width, avail.y),
          ImGuiChildFlags_None);
        drawDemoPanel();
        ImGui::EndChild();
    }

    void draw()
    {
        ImGuiIO& io = ImGui::GetIO();
        ImGui::SetNextWindowPos(ImVec2(0.f, 0.f));
        ImGui::SetNextWindowSize(io.DisplaySize);
        const ImGuiWindowFlags flags =
          ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize |
          ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoCollapse |
          ImGuiWindowFlags_NoBringToFrontOnFocus | ImGuiWindowFlags_NoScrollbar;

        ImGui::Begin("Splines", nullptr, flags);

        if (ImGui::BeginTabBar("##modes"))
        {
            if (
              ImGui::BeginTabItem(
                "BezierPolyLine editor",
                nullptr,
                switch_to_editor ? ImGuiTabItemFlags_SetSelected
                                 : ImGuiTabItemFlags_None))
            {
                switch_to_editor = false;
                if (mode != Mode::Editor)
                {
                    mode = Mode::Editor;
                    fit_requested = true;
                    view_ready = false;
                }
                drawEditor();
                ImGui::EndTabItem();
            }

            if (
              ImGui::BeginTabItem(
                "CrossValidatedFit demo",
                nullptr,
                (start_on_demo && !demo_selected)
                  ? ImGuiTabItemFlags_SetSelected
                  : ImGuiTabItemFlags_None))
            {
                demo_selected = true;
                if (mode != Mode::Demo)
                {
                    mode = Mode::Demo;
                    fit_requested = true;
                    view_ready = false;
                }
                drawDemo();
                ImGui::EndTabItem();
            }

            ImGui::EndTabBar();
        }

        ImGui::End();
    }
};

void
glfwErrorCallback(int error, const char* description)
{
    std::fprintf(stderr, "GLFW error %d: %s\n", error, description);
}

} // namespace

int
main(int argc, char** argv)
{
    bool start_demo = false;
    for (int k = 1; k < argc; ++k)
        if (std::string(argv[k]) == "--demo")
            start_demo = true;

    glfwSetErrorCallback(glfwErrorCallback);
    if (!glfwInit())
        return 1;

    const char* glsl_version = "#version 150";
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 2);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);

    GLFWwindow* window = glfwCreateWindow(
      1280,
      800,
      "Splines - BezierPolyLine / CrossValidatedFit",
      nullptr,
      nullptr);
    if (window == nullptr)
    {
        glfwTerminate();
        return 1;
    }

    glfwMakeContextCurrent(window);
    glfwSwapInterval(1);

    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;
    ImGui::StyleColorsDark();

    ImGui_ImplGlfw_InitForOpenGL(window, true);
    ImGui_ImplOpenGL3_Init(glsl_version);

    App app;
    app.start_on_demo = start_demo;

    while (!glfwWindowShouldClose(window))
    {
        glfwPollEvents();

        ImGui_ImplOpenGL3_NewFrame();
        ImGui_ImplGlfw_NewFrame();
        ImGui::NewFrame();

        app.draw();

        ImGui::Render();
        int width = 0, height = 0;
        glfwGetFramebufferSize(window, &width, &height);
        glViewport(0, 0, width, height);
        glClearColor(0.08f, 0.08f, 0.10f, 1.f);
        glClear(GL_COLOR_BUFFER_BIT);
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());

        glfwSwapBuffers(window);
    }

    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImGui::DestroyContext();

    glfwDestroyWindow(window);
    glfwTerminate();
    return 0;
}

// vim: fenc=utf-8 et:
