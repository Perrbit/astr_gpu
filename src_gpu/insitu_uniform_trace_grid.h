#pragma once

#include <viskores/cont/CellLocatorUniformGrid.h>
#include <viskores/cont/DataSet.h>
#include <viskores/filter/flow/worklet/CellInterpolationHelper.h>
#include <viskores/filter/flow/worklet/GridEvaluatorStatus.h>

namespace astr_insitu {

// The Cartesian tracer constructs a uniform structured grid with no ghost-cell
// marks. Select the same locator as the general evaluator without compiling its
// unstructured variants into every RK stage.
template<class Field>
class UniformTraceGrid : public viskores::cont::ExecutionObjectBase {
public:
  struct Device {
    viskores::exec::CellLocatorUniformGrid locator;
    viskores::exec::CellInterpolationHelper interpolation;
    typename Field::ExecutionType field;

    VISKORES_EXEC viskores::worklet::flow::GridEvaluatorStatus Evaluate(
        const viskores::Vec3f& point,viskores::FloatDefault,
        viskores::VecVariable<viskores::Vec3f,2>& out) const {
      viskores::worklet::flow::GridEvaluatorStatus status;
      viskores::Id cell=-1;
      viskores::Vec3f parametric;
      locator.FindCell(point,cell,parametric);
      if(cell==-1) {
        status.SetFail();
        status.SetSpatialBounds();
        return status;
      }
      viskores::UInt8 shape;
      viskores::IdComponent count;
      viskores::VecVariable<viskores::Id,8> indices;
      interpolation.GetCellInfo(cell,shape,count,indices);
      field.GetValue(indices,count,parametric,shape,out);
      status.SetOk();
      return status;
    }
  };

private:
  viskores::cont::CellLocatorUniformGrid locator;
  viskores::cont::CellInterpolationHelper interpolation;
  Field field;

public:
  UniformTraceGrid(const viskores::cont::DataSet& grid,const Field& field)
    : interpolation(grid.GetCellSet()),field(field) {
    locator.SetCoordinates(grid.GetCoordinateSystem());
    locator.SetCellSet(grid.GetCellSet());
    locator.Update();
  }
  auto PrepareForExecution(viskores::cont::DeviceAdapterId device,viskores::cont::Token& token) const {
    return Device{locator.PrepareForExecution(device,token),
      interpolation.PrepareForExecution(device,token),field.PrepareForExecution(device,token)};
  }
};

} // namespace astr_insitu
