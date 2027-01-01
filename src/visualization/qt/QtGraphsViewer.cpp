/**
 * @file QtGraphsViewer.cpp
 * @brief Qt Graphs line plots (1D) and surface plots (2D).
 */

#include "QtGraphsViewer.hpp"

#include "CFVTool_global.h"
#include "visualization/VtuWriter.hpp"

#include <QApplication>
#include <QFont>
#include <QLinearGradient>
#include <QList>
#include <QMainWindow>
#include <QMetaObject>
#include <QQmlError>
#include <QQuickItem>
#include <QQuickWidget>
#include <QStringList>
#include <QVBoxLayout>
#include <QVariant>
#include <QWidget>

#include <QtGraphs/QAbstractSeries>
#include <QtGraphs/QGraphsTheme>
#include <QtGraphs/QLineSeries>
#include <QtGraphs/QSurface3DSeries>
#include <QtGraphs/QSurfaceDataProxy>
#include <QtGraphs/QValue3DAxis>
#include <QtGraphs/QValueAxis>

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace CFVTool
{
    namespace
    {

        double axisMinX(const MeshStructure &mesh)
        {
            const int Nx = static_cast<int>(mesh.Dims[0]);
            if (mesh.Facecenters.X.size() >= Nx + 1)
            {
                return mesh.Facecenters.X[0];
            }
            return mesh.Cellcenters.X[0];
        }

        double axisMaxX(const MeshStructure &mesh)
        {
            const int Nx = static_cast<int>(mesh.Dims[0]);
            if (mesh.Facecenters.X.size() >= Nx + 1)
            {
                return mesh.Facecenters.X[Nx];
            }
            return mesh.Cellcenters.X[Nx - 1];
        }

        QApplication *ensureQApplication()
        {
            if (QApplication::instance() != nullptr)
            {
                return qobject_cast<QApplication *>(QApplication::instance());
            }
            static int argc = 1;
            static char arg0[] = "CFVTool";
            static char *argv[] = {arg0, nullptr};
            static auto *app = new QApplication(argc, argv);
            return app;
        }

        /** @brief Name of the first coordinate. */
        QString firstAxisName(const MeshStructure &mesh)
        {
            const double d = mesh.Dimension;
            const bool cartesian = dimIs(d, eCartesian_1D) || dimIs(d, eCartesian_2D) || dimIs(d, eCartesian_3D);
            return cartesian ? QStringLiteral("x") : QStringLiteral("r");
        }

        /** @brief Name of the second coordinate. */
        QString secondAxisName(const MeshStructure &mesh)
        {
            if (isCurvilinear(mesh))
            {
                return QStringLiteral("theta");
            }
            return dimIs(mesh.Dimension, eCylindrical_2D) ? QStringLiteral("z") : QStringLiteral("y");
        }

        /** @brief Range of the values with some space around them, also if they are all equal. */
        std::pair<double, double> paddedRange(double low, double high)
        {
            const double size = std::max(std::abs(low), std::abs(high));
            const double pad = high - low > 1e-9 * size ? 0.05 * (high - low) : std::max(0.05 * size, 1e-12);
            return {low - pad, high + pad};
        }

        QGraphsTheme *makeTheme()
        {
            auto *theme = new QGraphsTheme();
            theme->setColorScheme(QGraphsTheme::ColorScheme::Light);
            return theme;
        }

        /** @brief Load a plot type of the QtGraphs QML module. Throws `std::runtime_error` if that fails. */
        std::unique_ptr<QQuickWidget> loadView(const QString &type, const QVariantMap &properties)
        {
            auto view = std::make_unique<QQuickWidget>();
            view->setResizeMode(QQuickWidget::SizeRootObjectToView);
            view->setInitialProperties(properties);
            view->loadFromModule(QStringLiteral("QtGraphs"), type);
            if (view->status() != QQuickWidget::Ready || view->rootObject() == nullptr)
            {
                QStringList messages;
                for (const QQmlError &error : view->errors())
                {
                    messages.append(error.toString());
                }
                throw std::runtime_error("Qt Graphs could not load " + type.toStdString() + ": " + messages.join(QStringLiteral("; ")).toStdString());
            }
            return view;
        }

        QWidget *makeContainer(std::unique_ptr<QQuickWidget> view, const std::string &title)
        {
            auto *container = new QWidget();
            auto *layout = new QVBoxLayout(container);
            layout->setContentsMargins(0, 0, 0, 0);
            layout->addWidget(view.release());
            container->setWindowTitle(QString::fromStdString(title));
            container->resize(900, 600);
            return container;
        }

        QWidget *makeLinePlot1D(const MeshStructure &mesh,
                                const MatrixXd &interior,
                                const std::string &title)
        {
            const int Nx = static_cast<int>(mesh.Dims[0]);

            auto *series = new QLineSeries();
            series->setName(QString::fromStdString(title));
            series->setColor(QColor(31, 119, 180));
            series->setWidth(3.0);
            for (int i = 0; i < Nx; ++i)
            {
                series->append(mesh.Cellcenters.X[i], interior(i, 0));
            }

            auto *axisX = new QValueAxis();
            axisX->setTitleText(firstAxisName(mesh));
            axisX->setRange(axisMinX(mesh), axisMaxX(mesh));
            axisX->setLabelFormat(QStringLiteral("%.3g"));

            const auto [low, high] = paddedRange(interior.col(0).head(Nx).minCoeff(), interior.col(0).head(Nx).maxCoeff());
            auto *axisY = new QValueAxis();
            axisY->setTitleText(QStringLiteral("phi"));
            axisY->setRange(low, high);
            axisY->setLabelFormat(QStringLiteral("%.3g"));

            auto *theme = makeTheme();
            QGraphsLine grid = theme->grid();
            grid.setMainColor(QColor(200, 200, 200));
            grid.setMainWidth(1.0);
            theme->setGrid(grid);

            auto view = loadView(QStringLiteral("GraphsView"),
                                 {{QStringLiteral("seriesList"), QVariant::fromValue(QList<QAbstractSeries *>{series})},
                                  {QStringLiteral("axisX"), QVariant::fromValue(axisX)},
                                  {QStringLiteral("axisY"), QVariant::fromValue(axisY)},
                                  {QStringLiteral("theme"), QVariant::fromValue(theme)}});
            for (QObject *part : {static_cast<QObject *>(series), static_cast<QObject *>(axisX), static_cast<QObject *>(axisY), static_cast<QObject *>(theme)})
            {
                part->setParent(view.get());
            }
            return makeContainer(std::move(view), title);
        }

        /** @brief Axis with round numbers that covers the range from \p low to \p high. */
        QValue3DAxis *makeAxis3D(const QString &title, double low, double high)
        {
            const double rough = (high - low) / 5.0;
            const double power = std::pow(10.0, std::floor(std::log10(rough)));
            const double digit = rough / power;
            const double step = power * (digit < 1.5 ? 1.0 : digit < 3.5 ? 2.0
                                                         : digit < 7.5   ? 5.0
                                                                         : 10.0);
            const double first = std::floor(low / step + 1e-6);
            const double last = std::ceil(high / step - 1e-6);

            auto *axis = new QValue3DAxis();
            axis->setTitle(title);
            axis->setTitleVisible(true);
            axis->setLabelFormat(QStringLiteral("%.3g"));
            axis->setRange(static_cast<float>(first * step), static_cast<float>(last * step));
            axis->setSegmentCount(static_cast<int>(last - first));
            return axis;
        }

        /** @brief Height and colour show the value. A 3D mesh is cut in the middle of the third direction. */
        QWidget *makeSurface2D(const MeshStructure &mesh,
                               const MatrixXd &interior,
                               const std::string &title)
        {
            const Eigen::Index Nx = mesh.Dims[0];
            const Eigen::Index Ny = mesh.Dims[1];
            const Eigen::Index Nz = std::max(mesh.Dims[2], 1);
            if (Nx < 2 || Ny < 2)
            {
                throw std::invalid_argument("A surface plot needs at least two cells in both directions");
            }
            const Eigen::Map<const MatrixXd> phi(interior.data() + Nx * Ny * (Nz / 2), Nx, Ny);
            const VectorXd &x = mesh.Cellcenters.X;
            const VectorXd &y = mesh.Cellcenters.Y;

            QSurfaceDataArray rows;
            rows.reserve(Ny);
            for (Eigen::Index j = 0; j < Ny; ++j)
            {
                QSurfaceDataRow row;
                row.reserve(Nx);
                for (Eigen::Index i = 0; i < Nx; ++i)
                {
                    row.append(QSurfaceDataItem(static_cast<float>(x[i]), static_cast<float>(phi(i, j)), static_cast<float>(y[j])));
                }
                rows.append(row);
            }

            // From dark blue (low) to yellow (high).
            QLinearGradient colors;
            colors.setColorAt(0.0, QColor(68, 1, 84));
            colors.setColorAt(0.25, QColor(59, 82, 139));
            colors.setColorAt(0.5, QColor(33, 145, 140));
            colors.setColorAt(0.75, QColor(94, 201, 98));
            colors.setColorAt(1.0, QColor(253, 231, 37));
            auto *series = new QSurface3DSeries();
            series->dataProxy()->resetArray(rows); // the series stores the data, so it has to exist first
            series->setName(QString::fromStdString(title));
            series->setDrawMode(QSurface3DSeries::DrawSurfaceAndWireframe);
            series->setWireframeColor(QColor(60, 60, 60));
            series->setBaseGradient(colors);
            series->setColorStyle(QGraphsTheme::ColorStyle::RangeGradient);

            double low = phi.minCoeff();
            double high = phi.maxCoeff();
            if (high - low <= 1e-9 * std::max(std::abs(low), std::abs(high)))
            {
                std::tie(low, high) = paddedRange(low, high);
            }
            auto *theme = makeTheme();
            QFont font = theme->labelFont();
            font.setPointSize(40); // relative to the size of the graph
            theme->setLabelFont(font);
            auto view = loadView(QStringLiteral("Surface3D"),
                                 {{QStringLiteral("axisX"), QVariant::fromValue(makeAxis3D(firstAxisName(mesh), axisMinX(mesh), axisMaxX(mesh)))},
                                  {QStringLiteral("axisY"), QVariant::fromValue(makeAxis3D(QStringLiteral("phi"), low, high))},
                                  {QStringLiteral("axisZ"), QVariant::fromValue(makeAxis3D(secondAxisName(mesh), mesh.Facecenters.Y[0], mesh.Facecenters.Y[Ny]))},
                                  {QStringLiteral("theme"), QVariant::fromValue(theme)},
                                  {QStringLiteral("cameraXRotation"), -35.0},
                                  {QStringLiteral("cameraYRotation"), 25.0},
                                  {QStringLiteral("cameraZoomLevel"), 85.0}});
            if (!QMetaObject::invokeMethod(view->rootObject(), "addSeries", Q_ARG(QSurface3DSeries *, series)))
            {
                delete series;
                throw std::runtime_error("Qt Graphs could not add the surface to the plot");
            }
            return makeContainer(std::move(view), title);
        }

        QtPlotStyle resolveStyle(const MeshStructure &mesh, QtPlotStyle style)
        {
            if (style != QtPlotStyle::Auto)
            {
                return style;
            }
            if (mesh.Dims[1] <= 1)
            {
                return QtPlotStyle::Line1D;
            }
            return QtPlotStyle::Surface2D;
        }

    } // namespace

    QWidget *createScalarFieldPlotWidget(const MeshStructure &mesh,
                                         const CellVariable &field,
                                         const std::string &title,
                                         QtPlotStyle style)
    {
        ensureQApplication();

        const MatrixXd interior = interiorValues(field);
        const QtPlotStyle plot = resolveStyle(mesh, style);

        if (plot == QtPlotStyle::Line1D)
        {
            return makeLinePlot1D(mesh, interior, title);
        }
        return makeSurface2D(mesh, interior, title);
    }

    int showScalarFieldQt(const MeshStructure &mesh,
                          const CellVariable &field,
                          const std::string &title,
                          QtPlotStyle style)
    {
        QWidget *plotWidget = createScalarFieldPlotWidget(mesh, field, title, style);

        auto *window = new QMainWindow();
        window->setWindowTitle(QString::fromStdString(title));
        window->setCentralWidget(plotWidget);
        window->resize(plotWidget->size());
        window->show();

        return QApplication::exec();
    }

} // namespace CFVTool
