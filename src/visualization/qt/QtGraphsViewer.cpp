/**
 * @file QtGraphsViewer.cpp
 * @brief Qt Graphs line plots (1D) and multi-line field maps (2D).
 */

#include "QtGraphsViewer.hpp"

#include "CFVTool_global.h"

#include <QApplication>
#include <QList>
#include <QMainWindow>
#include <QQuickWidget>
#include <QVBoxLayout>
#include <QVariant>
#include <QWidget>

#include <QtGraphs/QAbstractSeries>
#include <QtGraphs/QLineSeries>
#include <QtGraphs/QValueAxis>

#include <algorithm>
#include <cmath>
#include <vector>

namespace CFVTool
{
    namespace
    {

        double interiorCellCenterX(const MeshStructure &mesh, int i)
        {
            return mesh.Cellcenters.X[i];
        }

        double interiorCellCenterY(const MeshStructure &mesh, int j)
        {
            return mesh.Cellcenters.Y[j];
        }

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

        QWidget *makeGraphsViewWidget(const QList<QAbstractSeries *> &series,
                                      QValueAxis *axisX,
                                      QValueAxis *axisY,
                                      const std::string &title)
        {
            auto *view = new QQuickWidget();
            view->setResizeMode(QQuickWidget::SizeRootObjectToView);
            view->setInitialProperties({
                {QStringLiteral("seriesList"), QVariant::fromValue(series)},
                {QStringLiteral("axisX"), QVariant::fromValue(axisX)},
                {QStringLiteral("axisY"), QVariant::fromValue(axisY)},
            });
            view->loadFromModule(QStringLiteral("QtGraphs"), QStringLiteral("GraphsView"));

            auto *container = new QWidget();
            auto *layout = new QVBoxLayout(container);
            layout->setContentsMargins(0, 0, 0, 0);
            layout->addWidget(view);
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
            for (int i = 0; i < Nx; ++i)
            {
                const double x = interiorCellCenterX(mesh, i);
                const double y = interior(i, 0);
                series->append(x, y);
            }

            double yMin = interior(0, 0);
            double yMax = interior(0, 0);
            for (int i = 0; i < Nx; ++i)
            {
                yMin = std::min(yMin, interior(i, 0));
                yMax = std::max(yMax, interior(i, 0));
            }
            const double yPad = std::max(1e-12, 0.05 * (yMax - yMin + 1e-30));

            auto *axisX = new QValueAxis();
            axisX->setTitleText(QStringLiteral("x"));
            axisX->setRange(axisMinX(mesh), axisMaxX(mesh));
            axisX->setLabelFormat(QStringLiteral("%.3g"));

            auto *axisY = new QValueAxis();
            axisY->setTitleText(QStringLiteral("phi"));
            axisY->setRange(yMin - yPad, yMax + yPad);
            axisY->setLabelFormat(QStringLiteral("%.3g"));

            return makeGraphsViewWidget({series}, axisX, axisY, title);
        }

        QWidget *makeFieldMap2D(const MeshStructure &mesh,
                                const MatrixXd &interior,
                                const std::string &title)
        {
            const int Nx = static_cast<int>(mesh.Dims[0]);
            const int Ny = static_cast<int>(mesh.Dims[1]);

            QList<QAbstractSeries *> seriesList;
            seriesList.reserve(Ny);

            double yMin = interior(0, 0);
            double yMax = interior(0, 0);
            for (int j = 0; j < Ny; ++j)
            {
                auto *series = new QLineSeries();
                series->setName(QStringLiteral("row %1").arg(j));
                for (int i = 0; i < Nx; ++i)
                {
                    const double x = interiorCellCenterX(mesh, i);
                    const double v = interior(i, j);
                    series->append(x, v);
                    yMin = std::min(yMin, v);
                    yMax = std::max(yMax, v);
                }
                seriesList.append(series);
            }

            const double yPad = std::max(1e-12, 0.05 * (yMax - yMin + 1e-30));

            auto *axisX = new QValueAxis();
            axisX->setTitleText(QStringLiteral("x"));
            axisX->setRange(axisMinX(mesh), axisMaxX(mesh));
            axisX->setLabelFormat(QStringLiteral("%.3g"));

            auto *axisY = new QValueAxis();
            axisY->setTitleText(QStringLiteral("phi"));
            axisY->setRange(yMin - yPad, yMax + yPad);
            axisY->setLabelFormat(QStringLiteral("%.3g"));

            return makeGraphsViewWidget(seriesList, axisX, axisY, title);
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
        return makeFieldMap2D(mesh, interior, title);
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
